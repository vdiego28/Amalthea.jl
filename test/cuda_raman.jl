include("native_raman.jl")
include("cuda_controls.jl")

function check_auto_envelope()
    input, grid, linop, rhs, _, _ = with_logger(NullLogger()) do
        Interface.prop_capillary_args(125e-6, 0.05, :N2, 1.0; λ0=800e-9,
            λlims=(400e-9, 2000e-9), trange=32e-12, envelope=true,
            plasma=false, kerr=true, raman=false, shotnoise=false,
            energy=5e-6, τfwhm=20e-15)
    end
    @test grid isa Grid.EnvGrid
    @test length(input) == RK45._GPU_ENV_KERR_N_THRESHOLD == 32768
    @test RK45._gpu_kernel_supports(rhs, linop)
    dt = 0.01
    opts = (; max_dt=dt, min_dt=dt)
    gpu = withenv("AMALTHEA_USE_RUST_CUDA_NATIVE" => "1", "AMALTHEA_NATIVE_GPU" => "auto") do
        @test RK45._gpu_native_eligible(rhs, linop, length(input))
        RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, dt; opts...)
    end
    try
        jl = RK45.PreconStepper(rhs, linop, copy(input), 0.0, dt; opts...)
        check_step!(jl, gpu; backend=:cuda, rtol=1e-12)
        check_effect(gpu.yn, jl.yn, input .* exp.(linop .* dt), 1e-6)
    finally
        finalize(gpu._handle)
    end
end

function check_molecular_policy(case)
    (; rhs, linop, input, dt) = case
    check_explicit_policy(rhs, linop, length(input))
    function cpu_stage(master, policy)
        s = withenv("AMALTHEA_USE_RUST_CUDA_NATIVE" => master, "AMALTHEA_NATIVE_GPU" => policy) do
            RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, dt; min_dt=dt, max_dt=dt)
        end
        try
            @test RK45._native_backend(s) === :cpu
            return native_stage(s)
        finally
            finalize(s._handle)
        end
    end
    reference = cpu_stage("1", "off")
    @test maximum(abs, reference) > 1e-8
    @test reference == cpu_stage("1", "auto") == cpu_stage("0", "on")
end

function check_molecular_trajectory(case, lines)
    (; rhs, linop, input, grid, dt, off) = case
    silica = lines === :silica
    opts = (; max_dt=dt, min_dt=dt)
    julia(f) = RK45.PreconStepper(f, linop, copy(input), 0.0, dt; opts...)
    # The single envelope vibration uses the same sampled impulse on all
    # three paths. Carrier and rotational responses still use the ADE.
    vibration = grid isa Grid.EnvGrid && lines == 1
    bound = silica ? 1e-10 : vibration ? 1e-12 : lines == 49 ? 1e-6 : 1.5e-6
    jl = julia(rhs)
    with_device_pair(rhs, linop, input, dt; opts...) do cpu, gpu
        lines == 50 && check_combined_lines(case, gpu, rhs.resp[2].thg)
        first = native_stage(cpu)
        @test maximum(abs, first) > 1e-8
        @test relative_error(native_stage(gpu), first) < 1e-9
        if vibration
            stage_error = relative_error(native_stage(gpu), jl.ks[1])
            println("Sampled vibration stage error=$stage_error")
            @test stage_error < 1e-13
        end
        for i in 1:6
            for s in (jl, cpu, gpu)
                @test RK45.step!(s)
                @test all(isfinite, s.yn)
            end
            @test cpu.tn == gpu.tn == jl.tn
            @test relative_error(gpu.yn, cpu.yn) < 1e-8
            if i == 1
                for j in 0:6
                    @test relative_error(native_stage(gpu, j), native_stage(cpu, j)) < 1e-9
                end
            end
        end
        @test jl.t <= grid.zmax < jl.tn
        @test relative_error(gpu.yn, jl.yn) < bound
        expected = copy(RK45.interpolate(jl, grid.zmax))
        actual = copy(RK45.interpolate(gpu, grid.zmax))
        @test relative_error(actual, RK45.interpolate(cpu, grid.zmax)) < 1e-8
        println("Molecular $lines Julia error=$(relative_error(actual, expected))")
        @test relative_error(actual, expected) < bound
        control = field_at!(julia(off), grid.zmax)
        check_effect(actual, expected, control, vibration ? 2e-5 : max(bound, 1e-8))
    end
    if silica || lines == 50
        trial = silica ? 100.0 : 1.0
        with_device_pair(rhs, linop, input, trial; max_dt=2trial) do cpu, gpu
            check_device_retry!(cpu, gpu; controller=1e-8, attempts=8, retry_tol=1e-7)
            compare_adaptive!(cpu, gpu, grid.zmax)
            if cpu.t == 0
                # For a small-amplitude silica pulse the first accepted
                # trial can already have crossed the requested zmax.
                compare_adaptive!(cpu, gpu, max(cpu.tn, gpu.tn))
                @test cpu.t > 0 && gpu.t > 0
            end
        end
    end
end

function check_cuda_raman()
    with_native_library() do
        real = molecular_fixture(Grid.RealGrid, :average)
        env = molecular_fixture(Grid.EnvGrid, :average)
        @testset "$label" for (label, base, lines, thg) in (
            ("Carrier vibration with THG", real, 1, true),
            ("Carrier vibration without THG", real, 1, false),
            ("Carrier rotation", real, 49, true),
            ("Carrier vibration and rotation", real, 50, true),
            ("Envelope vibration", env, 1, true),
            ("Envelope silica FFT", env, :silica, true),
        )
            rr = if lines === :silica
                scale = 2 * 0.18 * PhysData.ε_0 * PhysData.γ3_gas(:N2)
                Raman.raman_response(base.grid.to, :SiO2, scale)
            elseif lines == 1
                base.rr
            else
                Raman.raman_response(base.grid.to, :N2; rotation=true, vibration=lines == 50)
            end
            input, rhs = lines == 1 && thg ? (base.input, base.rhs) : base.build(rr, thg)
            @test input == base.input
            if lines === :silica
                @test rhs.resp[2].r isa Raman.RamanRespIntermediateBroadening
                input = 1e-2 .* input
            else
                @test length(Raman.flatten_sdo_oscillators(rr)) == lines <= RK45._GPU_RAMAN_MAX_OSCILLATORS
            end
            case = (; base..., rr, input, rhs)
            check_molecular_policy(case)
            with_cuda() do
                check_molecular_trajectory(case, lines)
            end
        end
        with_cuda() do
            @testset "Envelope Kerr auto threshold" check_auto_envelope()
        end
    end
end
