include("native_comparison.jl")
import Random: MersenneTwister

function gnlse_cases(args, options)
    setup(raman) = with_logger(NullLogger()) do
        Interface.prop_gnlse_args(args...; options..., raman, rng=MersenneTwister(42))
    end
    input, grid, linop, rhs, _, _ = setup(true)
    clean, _, linear, off, _, _ = setup(false)
    @test grid isa Grid.EnvGrid
    @test input == clean && linop == linear
    @test rhs isa NonlinearRHS.TransModeAvg
    @test length(off.resp) == 1
    @test Nonlinear.kerr_γ3(rhs.resp) == Nonlinear.kerr_γ3(off.resp) != 0
    polar = only(r for r in rhs.resp if r isa Nonlinear.RamanPolarEnv)
    @test isnothing(polar.rust_handle)
    return (; input, grid, linop, rhs, off, response=polar.r)
end

function check_silica()
    with_backend_defaults() do
        γ, β2, N, τ0, fr = 0.1, -1e-26, 4.0, 280e-15, 0.18
        τfwhm = 2asinh(1) * τ0
        power = N^2 * abs(β2) / ((1-fr)*γ*τ0^2)
        distance = π*τ0^2 / abs(β2)
        args = (γ, distance, [0.0, 0.0, β2])
        # Exercise the default shot noise and shock term on this path.
        options = (; λ0=835e-9, τfwhm, power, pulseshape=:sech, λlims=[450e-9, 8000e-9],
                   trange=4e-12, ramanmodel=:SiO2, fr)
        (; input, grid, linop, rhs, off, response) = gnlse_cases(args, options)
        @test response isa Raman.RamanRespIntermediateBroadening
        @test length(response.ωi) > 1
        noiseless = with_logger(NullLogger()) do
            first(Interface.prop_gnlse_args(args...; options..., shotnoise=false))
        end
        @test input == noiseless + Fields.ShotNoise(MersenneTwister(42))(grid)
        @test relative_error(input, noiseless) > 1e-10
        compare_fixed(rhs, linop, input, distance, distance/2000;
                      adaptive_step=true, retry=distance/200000, control=off, rtol=1e-10, effect_floor=1e-2)
    end
end

function check_sampled_raman(backend)
    with_backend_defaults() do
        args = (0.01, 0.03, [0.0, 0.0, -2e-26, 5e-41])
        sizes = Int[]
        @testset "Grid $resolution" for resolution in ((;), (; δt=2.5e-16), (; δt=1.25e-16))
            options = (; λ0=8e-7, λlims=(5.5e-7, 1.7e-6), τfwhm=2e-14, trange=4e-13,
                       shotnoise=false, power=2000.0, loss=1.5, resolution...)
            (; input, grid, linop, rhs, off, response) = gnlse_cases(args, options)
            @test response isa Raman.CombinedRamanResponse && response.sampled_fft
            @test only(response.Rs) isa Raman.RamanRespSingleDampedOscillator
            push!(sizes, length(grid.to))
            dt = 0.001
            make(T, transform) = T(transform, linop, copy(input), 0.0, dt; min_dt=dt, max_dt=dt)
            jl, clean = make(RK45.PreconStepper, rhs), make(RK45.PreconStepper, off)
            ru = device_stepper(backend, rhs, linop, input, dt; min_dt=dt, max_dt=dt)
            try
                check_step!(jl, ru; backend)
                @test RK45.step!(clean)
                @test clean.tn == jl.tn
                check_effect(ru.yn, jl.yn, clean.yn, 1e-6)
                # Continue from the observed first step, including FSAL.
                result = check_solve!(jl, ru, grid.zmax; rtol=1e-10, backend)
                check_effect(result.native, result.oracle, field_at!(clean, grid.zmax), 1e-3)
            finally
                finalize(ru._handle)
            end
        end
        @test length(sizes) == 3 && sizes[1] < sizes[2] < sizes[3]
    end
end
