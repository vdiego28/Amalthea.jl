using TestItems

@testitem "Native-Rust GPU dispatch policy (:off/:on/:auto)" tags=[:rust] begin
    using Amalthea
    include("native_comparison.jl")

    function fixture(trange; envelope=false, plasma=false)
        input, grid, linop, rhs, _, _ = with_logger(NullLogger()) do
            Interface.prop_capillary_args(125e-6, 0.15, :He, 1.0; λ0=800e-9,
                λlims=envelope ? (400e-9, 2000e-9) : (200e-9, 4e-6), trange,
                envelope, raman=false, plasma, kerr=true, shotnoise=false,
                energy=plasma === :ADK ? 1.6e-3 : 1e-6, τfwhm=30e-15)
        end
        @test grid isa (envelope ? Grid.EnvGrid : Grid.RealGrid)
        if plasma !== false
            rate = only(r.ratefunc for r in rhs.resp if r isa Nonlinear.PlasmaCumtrapz)
            @test rate isa (plasma === :ADK ? Ionisation.IonRateADK : Ionisation.IonRatePPTAccel)
        end
        return (; input, grid, linop, rhs)
    end

    function add_response(case, response)
        t = case.rhs
        rhs = NonlinearRHS.TransModeAvg(case.grid, t.FT, (t.resp[1], response),
                                        t.densityfun, t.norm!, t.aeff)
        return (; case..., rhs)
    end

    function adk_case(case, threshold)
        ionpot = PhysData.ionisation_potential(:He)
        rate = Ionisation.IonRateADK(ionpot; threshold)
        @test rate.threshold == threshold
        plasma = Nonlinear.PlasmaCumtrapz(case.grid.to, case.grid.to, rate, ionpot)
        return add_response(case, plasma)
    end

    function eligible(case, policy; master="1", n=length(case.input))
        withenv("AMALTHEA_USE_RUST_CUDA_NATIVE" => master, "AMALTHEA_NATIVE_GPU" => policy) do
            @test Config.backend_config().gpu_dispatch === (isnothing(policy) ? :auto : Symbol(policy))
            RK45._gpu_native_eligible(case.rhs, case.linop, n)
        end
    end

    # Construct only the CPU-selected paths in this policy test. Device
    # selection and numerical parity are checked in the required CUDA gate.
    function cpu_stepper(case, policy, dt)
        @test !eligible(case, policy)
        (; rhs, linop, input) = case
        s = withenv("AMALTHEA_USE_RUST_CUDA_NATIVE" => "1", "AMALTHEA_NATIVE_GPU" => policy) do
            RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, dt; min_dt=dt, max_dt=dt)
        end
        @test RK45._native_backend(s) === :cpu
        return s
    end

    function cpu_step(case, policy)
        dt = 0.005
        s = cpu_stepper(case, policy, dt)
        try
            @test RK45.step!(s)
            @test s.tn == dt && all(isfinite, s.yn)
            @test relative_error(s.yn, case.input) > 1e-13
            return copy(s.yn)
        finally
            finalize(s._handle)
        end
    end

    function check_threshold(small, large, threshold)
        @test length(small.input) < threshold <= length(large.input)
        for case in (small, large)
            @test RK45._gpu_kernel_supports(case.rhs, case.linop)
            @test !eligible(case, "on"; master=nothing)
            @test !eligible(case, "on"; master="0")
            @test !eligible(case, "off")
            @test eligible(case, "on")
            for policy in (nothing, "auto")
                @test eligible(case, policy) == (length(case.input) >= threshold)
            end
        end
        for n in threshold-1:threshold+1
            @test eligible(large, "auto"; n) == (n >= threshold)
        end
        @test cpu_step(small, nothing) == cpu_step(small, "off")
    end

    function check_raman_policy(carrier, envelope)
        @test RK45._GPU_RAMAN_MAX_OSCILLATORS == 64
        @test all(isnothing, (RK45._GPU_RAMAN_REAL_THG_TRUE_N_THRESHOLD,
            RK45._GPU_RAMAN_REAL_THG_FALSE_N_THRESHOLD, RK45._GPU_RAMAN_ENV_N_THRESHOLD,
            RK45._GPU_RAMAN_ROTATIONAL_N_THRESHOLD))
        @testset "Raman bank of $n" for n in (0, 1, 63, 64, 65)
            t = envelope.grid.to
            weight = PhysData.ε_0 * PhysData.γ3_gas(:He) / max(n, 1)
            oscillators = [Raman.RamanRespNormedSingleDampedOscillator(weight, (1+i)*1e13, 1e-12)
                           for i in 1:n]
            rr = Raman.CombinedRamanResponse(t, oscillators)
            @test length(Raman.flatten_sdo_oscillators(rr)) == n
            case = add_response(envelope, Nonlinear.RamanPolarEnv(t, rr))
            @test RK45._gpu_kernel_supports(case.rhs, case.linop) == (1 <= n <= 64)
            @test eligible(case, "on") == (1 <= n <= 64)
            @test !eligible(case, "auto"; n=65536)
            if n == 64
                cpu_step(case, "auto")
            end
        end
        @testset "Carrier Raman rotation=$rotation thg=$thg" for rotation in (false, true), thg in (false, true)
            t = carrier.grid.to
            rr = Raman.raman_response(t, :N2; rotation, vibration=!rotation)
            case = add_response(carrier, Nonlinear.RamanPolarField(t, rr; thg))
            @test eligible(case, "on")
            @test isnothing(RK45._gpu_raman_auto_threshold(case.rhs))
            @test !eligible(case, "auto"; n=65536)
        end
    end

    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        with_backend_defaults() do
            small = fixture(1e-12)
            @testset "Carrier Kerr" begin
                @test RK45._GPU_KERR_ONLY_N_THRESHOLD == 16384
                check_threshold(small, fixture(4e-12), 16384)
            end
            @testset "Envelope Kerr" begin
                below, at = fixture(8e-12; envelope=true), fixture(32e-12; envelope=true)
                @test length(below.input) == 8192
                @test length(at.input) == RK45._GPU_ENV_KERR_N_THRESHOLD == 32768
                check_threshold(below, at, 32768)
            end
            @testset "PPT" begin
                @test RK45._GPU_PPT_N_THRESHOLD == 8192
                check_threshold(fixture(1e-12; plasma=true), fixture(2e-12; plasma=true), 8192)
            end
            @testset "ADK" begin
                @test RK45._GPU_ADK_N_THRESHOLD == 8193
                large = fixture(2e-12; plasma=:ADK)
                check_threshold(fixture(1e-12; plasma=:ADK), large, 8193)
                unthresholded = adk_case(large, false)
                @test !RK45._gpu_kernel_supports(unthresholded.rhs, large.linop)
                @test !eligible(unthresholded, "auto")
                # With threshold=false the CPU formula is singular at
                # zero. Only check selection of the live fallback here.
                finalize(cpu_stepper(unthresholded, "on", 0.005)._handle)
            end
            envelope = fixture(0.5e-12; envelope=true)
            @testset "Manually constructed EnvGrid plasma stays on CPU" begin
                # The Julia reference has no complex plasma response.
                # This low-level check covers dispatch and step parity only.
                case = adk_case(envelope, true)
                @test !RK45._gpu_kernel_supports(case.rhs, case.linop)
                @test cpu_step(case, "on") ≈ cpu_step(case, "off") rtol=1e-13
            end
            check_raman_policy(small, envelope)
        end
    end
end
