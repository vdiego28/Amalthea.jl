include("native_spatial.jl")
import Random: MersenneTwister

function capillary_noise(grid_type)
    setup(shotnoise) = with_logger(NullLogger()) do
        Interface.prop_capillary_args(125e-6, 0.15, :He, 1.0; λ0=800e-9,
            λlims=(200e-9, 4e-6), trange=1e-12, raman=false, plasma=false,
            kerr=true, shotnoise, energy=1e-6, τfwhm=30e-15,
            rng=MersenneTwister(42), envelope=grid_type === Grid.EnvGrid)
    end
    noisy, grid, linop, oracle, _, _ = setup(true)
    second, _, l2, rhs, _, _ = setup(true)
    clean, _, l3, control, _, _ = setup(false)
    @test grid isa grid_type
    @test oracle isa NonlinearRHS.TransModeAvg
    @test noisy == second == clean + Fields.ShotNoise(MersenneTwister(42))(grid)
    @test linop == l2 == l3
    return (; noisy, clean, grid, linop, oracle, rhs, control, dt=0.01)
end

function radial_noise(grid_type)
    (; input, grid, space, linop, rhs, dt) = spatial_kerr(grid_type, true)
    sample(seed) = Fields.generate_noise_field(grid; rng=MersenneTwister(seed), nmodes=space.N)
    noise = sample(7)
    @test size(input) == size(noise)
    @test noise == sample(7) != sample(8)
    # The low-level radial setup accepts an explicit spectral field.
    return (; noisy=input + noise, clean=input, grid, linop, oracle=rhs, rhs, control=rhs, dt)
end

function check_shotnoise(grid_type, radial)
    with_backend_defaults() do
        case = radial ? radial_noise(grid_type) : capillary_noise(grid_type)
        (; noisy, clean, grid, linop, oracle, rhs, control, dt) = case
        @test all(t -> isnothing(t.Et_noise) && isnothing(t.Et_nl), (oracle, rhs, control))
        @test relative_error(noisy, clean) > 1e-10
        @testset "Accepted step, with and without noise" begin
            function pair(transform, input, reference)
                jl = RK45.PreconStepper(reference, linop, copy(input), 0.0, dt)
                ru = RK45.RustNativeStepper(transform, linop, copy(input), 0.0, dt)
                try
                    check_step!(jl, ru; rtol=1e-10)
                    return copy(jl.yn), copy(ru.yn)
                finally
                    finalize(ru._handle)
                end
            end
            jl_noisy, ru_noisy = pair(rhs, noisy, oracle)
            jl0, ru0 = pair(control, clean, control)
            @test relative_error(ru_noisy, ru0) > 1e-10
            check_effect(ru_noisy, jl_noisy, jl0, 1e-10)
        end
        @testset "Input noise survives the solve" begin
            opts = (; min_dt=dt, max_dt=dt)
            jl = RK45.PreconStepper(oracle, linop, copy(noisy), 0.0, dt; opts...)
            ru = RK45.RustNativeStepper(rhs, linop, copy(noisy), 0.0, dt; opts...)
            try
                result = check_solve!(jl, ru, grid.zmax; rtol=1e-10)
                off = RK45.PreconStepper(control, linop, copy(clean), 0.0, dt; opts...)
                check_effect(result.native, result.oracle, field_at!(off, grid.zmax), 1e-10)
            finally
                finalize(ru._handle)
            end
        end
    end
end
