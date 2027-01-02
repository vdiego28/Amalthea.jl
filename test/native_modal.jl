include("native_comparison.jl")

capillary_mode(; gas=:Ar, kwargs...) = Capillary.MarcatiliMode(125e-6, gas, 1.0; kwargs...)

function modal_fixture(modes; grid_type=Grid.RealGrid, gas=:Ar, full=false, components=:y, taper=false,
                       distance=0.05, mfcn=512, raman=:none, energy=5e-6, thg=true,
                       rotation=false)
    grid = grid_type(distance, 800e-9, (400e-9, 2000e-9), 0.5e-12)
    density = PhysData.density(gas, 1.0)
    γ3 = PhysData.γ3_gas(gas)
    kerr = grid isa Grid.RealGrid ? Nonlinear.Kerr_field(γ3) : Nonlinear.Kerr_env(γ3)
    responses = if raman == :none
        (kerr,)
    else
        rr = Raman.raman_response(grid.to, gas; rotation, vibration=!rotation)
        @test raman in (:env, :field)
        polar = raman == :env ? Nonlinear.RamanPolarEnv(grid.to, rr) :
                                Nonlinear.RamanPolarField(grid.to, rr; thg)
        @test isnothing(polar.rust_handle)
        (kerr, polar)
    end
    linop = taper ? LinearOps.make_linop(grid, modes, grid.referenceλ) :
                    LinearOps.make_const_linop(grid, modes, grid.referenceλ)
    pulse = Fields.GaussField(; λ0=grid.referenceλ, τfwhm=20e-15, energy)
    input, rhs, FT = with_logger(NullLogger()) do
        Amalthea.setup(grid, z -> density, responses, pulse, modes, components; full, mfcn)
    end
    @test rhs isa NonlinearRHS.TransModal
    @test rhs.full == full && rhs.mfcn == mfcn
    @test rhs.ts.npol == (components == :xy ? 2 : 1)
    @test rhs.ts.indices == (components == :xy ? (1:2) : components == :x ? 1 : 2)
    @test size(input) == (length(grid.ω), length(modes))
    if taper
        @test linop isa Capillary.ZDepLinopModalTaper
    else
        @test size(input) == size(linop)
    end
    @test norm(input[:, 1]) > 0
    return (; rhs, linop, input, grid, FT, dt=0.001)
end

function modal_solve(case; rtol=1e-9, step_rtol=1e-10, adaptive_step=true, kwargs...)
    (; rhs, linop, input, grid, dt) = case
    compare_fixed(rhs, linop, input, grid.zmax, dt; rtol, step_rtol, adaptive_step, kwargs...)
end

function modal_derivative(case)
    field = similar(case.input)
    case.rhs(field, case.input, 0.0)
    @test all(isfinite, field)
    field
end

function check_mode_transfer(wrapper=nothing)
    with_backend_defaults() do
        modes = if wrapper === nothing
            (capillary_mode(), capillary_mode(m=2))
        else
            tube_radius, Ntubes = 10e-6, 6
            tube = wrapper === Antiresonant.VincettiMode
            radius = tube ? Antiresonant.getRco(tube_radius, Ntubes, 5e-6) : 125e-6
            extra = tube ? (; tube_radius, Ntubes) : (;)
            ntuple(m -> wrapper(radius, :Ar, 1.0; m, wallthickness=700e-9, loss=false, extra...), 2)
        end
        @test Modes.orthonormal(modes)
        case = modal_fixture(modes; distance=0.1)
        @test all(iszero, case.input[:, 2])
        if !isnothing(wrapper)
            @test all(m -> m isa wrapper, modes)
            (; grid, input, rhs, linop, dt) = case
            core = LinearOps.make_const_linop(grid, map(m -> m.m, modes), grid.referenceλ)
            @test relative_error(linop, core) > 1e-6
            observed_solve(RK45.RustNativeStepper) do
                RK45.solve_precon(rhs, linop, copy(input), 0.0, dt, dt; max_dt=dt, min_dt=dt)
            end
        end
        if wrapper === Antiresonant.VincettiMode
            # At this core radius the 1 mm adaptive trial is rejected.
            # Compare unchanged state and the retry at a common smaller dt.
            @testset "Rejected trial and accepted retry" begin
                jl = RK45.PreconStepper(rhs, linop, copy(input), 0.0, dt)
                ru = RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, dt)
                try
                    check_rejected_retry!(jl, ru, dt/100)
                finally
                    finalize(ru._handle)
                end
            end
        end
        result = modal_solve(case; rtol=1e-6, adaptive_step=wrapper !== Antiresonant.VincettiMode)
        for field in (result.oracle, result.native)
            fraction = sum(abs2, field[:, 2]) / sum(abs2, field)
            println("HE12 spectral power fraction=$fraction")
            @test fraction > 1e-6
        end
        @test result.native[:, 2] ≈ result.oracle[:, 2] rtol=1e-6
    end
end

function check_higher_radial_modes()
    with_backend_defaults() do
        @testset "HE$(n)m projection" for n in (1, 2)
            # J₀ and J₁ both reach their third zero beyond argument 8.
            modes = ntuple(m -> capillary_mode(; n, m), 4)
            case = modal_fixture(modes; distance=0.01)
            (; grid, rhs, linop, input, FT) = case
            @test all(iszero, input[:, 2:end])
            fixed = modal_solve(case; step_rtol=1e-13)
            @test norm(fixed.oracle[:, 3]) > 1e-6 * norm(fixed.oracle)
            @test relative_error(fixed.native[:, 3:end], fixed.oracle[:, 3:end]) < 1e-9
            function propagate(backend, flag)
                output = Output.MemoryOutput(0.0, grid.zmax, 7)
                observed_solve(backend; native=flag) do
                    Amalthea.run(copy(input), grid, linop, rhs, FT, output; status_period=Inf)
                end
                @test output["z"] ≈ range(0.0, grid.zmax; length=7)
                return output["Eω"]
            end
            oracle = propagate(RK45.PreconStepper, "0")
            native = propagate(RK45.RustNativeStepper, "1")
            @test relative_error(native, oracle) < 1e-6
            @test relative_error(native[:, 3:end, :], oracle[:, 3:end, :]) < 1e-6
            println("HE$(n)m adaptive field error=$(relative_error(native, oracle))")
        end
    end
end

function check_modal_orders(full)
    with_backend_defaults() do
        if full
            @testset "Axisymmetric HE11" begin
                modes = (capillary_mode(),)
                angular = modal_fixture(modes; full=true, mfcn=2000)
                radial = modal_fixture(modes)
                @test angular.input == radial.input
                a = modal_solve(angular; rtol=1e-10)
                r = modal_solve(radial)
                @test a.native ≈ r.native rtol=1e-6
                @test a.oracle ≈ r.oracle rtol=1e-6
            end
        end
        @testset "$kind n=$n" for (kind, n) in ((:HE, 2), (:TE, 0), (:TM, 0))
            modes = (capillary_mode(; kind, n),)
            # For θ=0 the TM projection onto y vanishes. Test that
            # boundary separately from the active x trajectory.
            components = !full && kind === :TM ? :x : :y
            case = modal_fixture(modes; components, full, mfcn=full ? 2000 : 512)
            modal_solve(case; rtol=full ? 1e-10 : 1e-9)
            if components === :x
                inactive = modal_fixture(modes; components=:y)
                @test all(iszero, modal_derivative(inactive))
                (; rhs, linop, input, grid, dt) = inactive
                opts = (; min_dt=dt, max_dt=dt)
                jl = RK45.PreconStepper(rhs, linop, copy(input), 0.0, dt; opts...)
                ru = RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, dt; opts...)
                try
                    result = check_solve!(jl, ru, grid.zmax; rtol=1e-9)
                    @test result.native ≈ input .* exp.(linop .* grid.zmax) rtol=1e-12
                finally
                    finalize(ru._handle)
                end
            end
        end
    end
end

function check_rotated_projection(grid_type, ϕ, full)
    modes = (capillary_mode(; ϕ),)
    options = (; grid_type, full, mfcn=full ? 2000 : 512)
    vector = modal_fixture(modes; components=:xy, options...)
    projected = modal_fixture(modes; components=:y, options...)
    @test vector.input == projected.input
    combined = modal_derivative(vector)
    # For a linearly polarised beam the y-only response contains three
    # factors of cos(ϕ) in the Kerr term and one on projection back.
    @test norm(combined) > 0
    @test modal_derivative(projected) ≈ cos(ϕ)^4 .* combined rtol=1e-10
    modal_solve(vector)
end

function check_modal_refusal(case, reason)
    (; rhs, linop, input, dt) = case
    check_ineligible(reason) do
        RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, dt)
    end
end

function check_vector_modal()
    with_backend_defaults() do
        @testset "Two polarisations, full=$full" for full in (false, true)
            check_rotated_projection(Grid.RealGrid, π/4, full)
        end
        @testset "Unequal components" begin
            check_rotated_projection(Grid.RealGrid, π/6, false)
        end
        @testset "Raman requires one polarisation" begin
            modes = (capillary_mode(; gas=:N2, ϕ=π/4),)
            case = modal_fixture(modes; gas=:N2, components=:xy, raman=:field)
            check_modal_refusal(case, "supported natively for npol=1")
        end
    end
end

function check_envelope_modal()
    with_backend_defaults() do
        grid_type = Grid.EnvGrid
        @testset "One polarisation, full=$full" for full in (false, true)
            modal_solve(modal_fixture((capillary_mode(),); grid_type, full))
        end
        @testset "Equal components" begin
            check_rotated_projection(grid_type, π/4, false)
        end
        @testset "Quadrature components" begin
            # Relative phase π/2 reverses the conjugate cross term.
            modes = (capillary_mode(), capillary_mode(; ϕ=π/2))
            case = modal_fixture(modes; components=:xy, grid_type)
            @test all(iszero, case.input[:, 2])
            scalar = modal_derivative(case)[:, 1]
            case.input[:, 2] .= (0.5im) .* case.input[:, 1]
            derivative = modal_derivative(case)
            @test derivative[:, 1] ≈ (1 + 0.25/3) .* scalar rtol=1e-10
            @test derivative[:, 2] ≈ (0.5im * (0.25 + 1/3)) .* scalar rtol=1e-10
            modal_solve(case)
        end
        @testset "Modal Raman requires a real field" begin
            modes = (capillary_mode(; gas=:N2),)
            field = modal_fixture(modes; gas=:N2, grid_type, raman=:field)
            check_modal_refusal(field, "supported natively for RealGrid")
            envelope = modal_fixture(modes; gas=:N2, grid_type, raman=:env)
            check_modal_refusal(envelope, "modal: only Kerr and/or Raman (RealGrid)")
        end
    end
end

function check_modal_raman(; threaded=false)
    with_backend_defaults() do
        modes = (capillary_mode(; gas=:N2),)
        case = modal_fixture(modes; gas=:N2, raman=:field)
        off = modal_fixture(modes; gas=:N2)
        @test case.input == off.input && case.linop == off.linop
        # The native ADE and Julia FFT have a method difference.
        options = (; control=off.rhs, rtol=1.5e-6)
        if threaded
            (; rhs, linop, input, grid, dt) = case
            compare_threads(rhs, linop, input, grid.zmax, dt; options...)
        else
            modal_solve(case; step_rtol=1e-7, options...)
        end
    end
end

function check_modal_workers()
    with_backend_defaults() do
        he11 = capillary_mode()
        he12 = capillary_mode(m=2)
        rotated = capillary_mode(ϕ=π/4)
        @testset "$label" for (label, modes, components, full) in (
            ("HE11 radial", (he11,), :y, false),
            ("HE11 full", (he11,), :y, true),
            ("HE11 and HE12", (he11, he12), :y, false),
            ("Two polarisations", (rotated,), :xy, false),
        )
            (; rhs, linop, input, grid, dt) = modal_fixture(modes; components, full, mfcn=2000)
            compare_threads(rhs, linop, input, grid.zmax, dt)
        end
        @testset "Worker-local Raman scratch" begin
            check_modal_raman(; threaded=true)
        end
        @testset "GC and default cubature budget" begin
            (; rhs, linop, input, grid, dt) = modal_fixture((he11,))
            compare_threads(rhs, linop, input, grid.zmax, dt; gc_cycles=6)
        end
    end
end

function check_reduced_taper(radius, distance)
    make(m; model=:reduced, loss=true) =
        Capillary.MarcatiliMode(radius, :Ar, 1.0; m, model, loss)
    @testset "Reduced taper, loss=$loss" for loss in (true, false)
        case = modal_fixture((make(1; loss), make(2; loss)); taper=true, distance)
        (; rhs, linop, input, dt) = case
        ru = RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, dt; flength=distance)
        try
            op = similar(input)
            for z in (0.0, 0.37distance, distance)
                linop(op, z)
                actual = native_operator(ru, z)
                @test real.(actual) ≈ real.(op) rtol=1e-13
                @test relative_error(actual, op) < 1e-8
                @test loss == any(<(0), real.(op))
            end
        finally
            finalize(ru._handle)
        end
        profile_step(case, dt, 1e-8; fixed=true)
    end
    for other in (make(2; model=:full), make(2; loss=false))
        case = modal_fixture((make(1), other); taper=true, distance)
        check_ineligible("share the model and loss setting") do
            RK45.RustNativeStepper(case.rhs, case.linop, copy(case.input), 0.0, case.dt;
                                   flength=distance)
        end
    end
end

function check_modal_taper()
    with_backend_defaults() do
        distance, dt = 0.05, 0.001
        radius(z) = 125e-6 - 25e-6 * (z / distance)
        check_reduced_taper(radius, distance)
        make_mode(a, kind, n, m) = Capillary.MarcatiliMode(a, :Ar, 1.0; kind, n, m)
        @testset "$label" for (label, kind, n, count, components) in (
            ("HE11", :HE, 1, 1, :y), ("HE21", :HE, 2, 1, :y),
            ("TE01", :TE, 0, 1, :y), ("TM01 active", :TM, 0, 1, :x),
            ("TM01 inactive", :TM, 0, 1, :y), ("HE11 and HE12", :HE, 1, 2, :y),
        )
            modes(a) = ntuple(m -> make_mode(a, kind, n, m), count)
            case = modal_fixture(modes(radius); taper=true, components, distance)
            control = modal_fixture(modes(radius(0.0)); components, distance)
            @test case.linop.a === radius
            @test case.linop.a_x[[1, end]] == [0.0, distance]
            @test case.linop.a_y ≈ radius.(case.linop.a_x) rtol=1e-14
            if label == "HE11"
                check_modal_refusal(case, "requires a finite `flength`")
            end
            if kind === :TM && components === :y
                check_spatial_interpolation(case; rtol=1e-8)
            else
                profile_step(case, dt, 1e-8; fixed=true)
            end
            result = compare_profile(case, control, dt)
            linear = profile_reference(case, dt; rhs=zero_response!)
            if kind === :TM && components === :y
                @test all(iszero, modal_derivative(case))
                @test result.oracle == linear
            else
                check_effect(result.native, result.oracle, linear, 1e-6)
            end
            if count == 2
                @test all(iszero, case.input[:, 2])
                for field in (result.oracle, result.native)
                    fraction = sum(abs2, field[:, 2]) / sum(abs2, field)
                    @test fraction > 1e-9
                    println("Taper HE12 power fraction=$fraction")
                end
            end
        end
    end
end
