include("native_spatial.jl")
include("cuda_controls.jl")

function dense_capillary(; modal=false)
    input, grid, linop, rhs, _, _ = with_logger(NullLogger()) do
        if modal
            Interface.prop_capillary_args(125e-6, 0.1, :Ar, 1.0; λ0=800e-9,
                λlims=(400e-9, 2000e-9), trange=0.5e-12, raman=false, plasma=false,
                kerr=true, shotnoise=false, energy=5e-6, τfwhm=20e-15, modes=2)
        else
            Interface.prop_capillary_args(125e-6, 0.15, :He, 1.0; λ0=800e-9,
                λlims=(200e-9, 4e-6), trange=1e-12, raman=false, plasma=false,
                kerr=true, shotnoise=false, energy=1e-6, τfwhm=30e-15)
        end
    end
    @test rhs isa (modal ? NonlinearRHS.TransModal : NonlinearRHS.TransModeAvg)
    return (; input, grid, linop, rhs)
end

function dense_stepper(case, h, backend)
    (; input, linop, rhs) = case
    opts = (; min_dt=h, max_dt=h)
    if backend === :julia
        return RK45.PreconStepper(rhs, linop, copy(input), 0.0, h; opts...)
    end
    return device_stepper(backend, rhs, linop, input, h; opts...)
end

function dense_order(errors, low, high)
    @test all(x -> isfinite(x) && x > 0, errors)
    ratios = errors[1:end-1] ./ errors[2:end]
    println("Maximum local errors=$errors, halving ratios=$ratios")
    @test all(r -> low < r < high, ratios)
end

function check_dense_order(backend)
    case = dense_capillary()
    cpu = backend === :cpu
    hs = cpu ? (0.04, 0.02, 0.01, 0.005) : (0.04, 0.02, 0.01)
    native_errors, julia_errors, quartic_errors = Float64[], Float64[], Float64[]
    @testset "Step $h" for h in hs
        fine = dense_stepper(case, h/32, :julia)
        jl = dense_stepper(case, h, :julia)
        ru = dense_stepper(case, h, backend)
        try
            check_step!(jl, ru; rtol=cpu ? 1e-12 : 1e-10, backend)
            accepted = copy(ru.yn)
            native, julia, old = 0.0, 0.0, 0.0
            for θ in (0.15, 0.35, 0.55, 0.75, 0.9)
                t = θ*h
                # Queries are sorted. Reuse one independent fine solve
                # instead of reinitialising the backend at every position.
                while fine.tn < t
                    RK45.step!(fine) || error("Fixed reference step was rejected")
                end
                @test fine.t <= t <= fine.tn
                reference = copy(RK45.interpolate(fine, t))
                actual = RK45.interpolate(ru, t)
                native = max(native, relative_error(actual, reference))
                if cpu
                    expected = RK45.interpolate(jl, t)
                    @test relative_error(actual, expected) < 1e-12
                    julia = max(julia, relative_error(expected, reference))
                    old = max(old, relative_error(quartic(ru, θ), reference))
                else
                    @test actual ≈ quartic(ru, θ) rtol=1e-12
                end
            end
            @test isequal(accepted, ru.yn)
            @test isequal(RK45.interpolate(ru, 0.0), case.input)
            @test isequal(RK45.interpolate(ru, h), accepted)
            @test_throws "Attempting to extrapolate" RK45.interpolate(ru, nextfloat(h))
            push!(native_errors, native)
            if cpu
                push!(julia_errors, julia)
                push!(quartic_errors, old)
            end
        finally
            finalize(ru._handle)
        end
    end
    if cpu
        dense_order(native_errors, 40, 100)
        dense_order(julia_errors, 40, 100)
        dense_order(quartic_errors, 16, 64)
        @test last(native_errors) < last(quartic_errors) / 10
    else
        @test first(native_errors) > 1e-8
        dense_order(native_errors, 16, 64)
    end
end

function check_dense_geometries()
    @testset "$geometry" for (geometry, h) in ((:radial, 0.01), (:modal, 0.02), (:free, 0.002))
        case = geometry === :modal ? dense_capillary(modal=true) :
               spatial_kerr(Grid.RealGrid, geometry === :radial)
        jl = dense_stepper(case, h, :julia)
        ru = dense_stepper(case, h, :cpu)
        try
            check_step!(jl, ru; rtol=1e-12)
            accepted = copy(ru.yn)
            differences = Float64[]
            for θ in (0.25, 0.6, 0.85)
                actual = RK45.interpolate(ru, θ*h)
                expected = RK45.interpolate(jl, θ*h)
                @test relative_error(actual, expected) < 1e-12
                @test relative_error(expected, case.input .* exp.(case.linop .* (θ*h))) > 1e-9
                push!(differences, relative_error(quartic(ru, θ), expected))
            end
            println("$geometry quartic discrepancies=$differences")
            @test maximum(differences) > 1e-12
            @test isequal(accepted, ru.yn)
            check_step!(jl, ru; rtol=1e-12)
        finally
            finalize(ru._handle)
        end
    end
end

function check_cuda_dense()
    with_cuda() do
        case = dense_capillary()
        h = 0.01
        with_device_pair(case.rhs, case.linop, case.input, h; min_dt=h, max_dt=h) do cpu, gpu
            @test RK45.step!(gpu)
            midpoint = RK45.interpolate(gpu, h/2)
            @test size(midpoint) == size(case.input)
            @test all(isfinite, midpoint) && norm(midpoint) > 0
            @testset "Propagator at $frac" for frac in (0.25, 0.6, 1.0)
                a = propagated(gpu, case.input, frac*h)
                b = propagated(cpu, case.input, frac*h)
                exact = case.input .* exp.(case.linop .* (frac*h))
                @test relative_error(a, b) < 1e-14
                @test relative_error(a, exact) < 1e-14
            end
        end
        check_dense_order(:cuda)
    end
end
