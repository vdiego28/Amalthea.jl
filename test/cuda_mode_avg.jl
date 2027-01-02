include("native_comparison.jl")
include("cuda_controls.jl")

function mode_avg_case(model)
    kerr = model === :kerr
    argon = model === :argon
    args = (125e-6, kerr ? 0.15 : 0.02, argon ? :Ar : :He, 1.0)
    kw = (; λ0=800e-9, λlims=(kerr || argon ? 200e-9 : 150e-9, 4e-6),
          trange=kerr || argon ? 1e-12 : 0.5e-12, raman=false, shotnoise=false,
          energy=kerr ? 1e-6 : argon ? 6e-6 : 1.6e-3, τfwhm=argon ? 15e-15 : 30e-15)
    plasma = kerr ? false : model === :adk ? :ADK : true
    function setup(native; active=plasma)
        withenv("AMALTHEA_USE_RUST_NATIVE" => native, "AMALTHEA_USE_RUST_IONISATION" => native) do
            local input, grid, linop, rhs, _, _ = with_logger(NullLogger()) do
                Interface.prop_capillary_args(args...; kw..., plasma=active, kerr=true)
            end
            @test grid isa Grid.RealGrid && rhs isa NonlinearRHS.TransModeAvg
            terms = filter(r -> r isa Nonlinear.PlasmaCumtrapz, rhs.resp)
            if active === false
                @test isempty(terms)
            else
                rate = only(terms).ratefunc
                @test rate isa (active === :ADK ? Ionisation.IonRateADK : Ionisation.IonRatePPTAccel)
                @test isnothing(rate.rust_handle) == (native == "0")
            end
            return input, linop, rhs
        end
    end
    input, linop, rhs = setup("1")
    ref, ref_linop, oracle = setup("0")
    @test input == ref && linop == ref_linop
    dt = kerr ? 0.01 : 0.005
    distance = args[2]
    linear = input .* exp.(linop .* distance)
    control = if kerr
        linear
    else
        off, off_linop, kerr_rhs = setup("0"; active=false)
        @test off == input && off_linop == linop
        field_at!(RK45.PreconStepper(kerr_rhs, linop, copy(input), 0.0, dt;
                                      min_dt=dt, max_dt=dt), distance)
    end
    if !kerr
        @test only(r.ratefunc for r in rhs.resp if r isa Nonlinear.PlasmaCumtrapz).rust_handle.ptr != C_NULL
        @test isnothing(only(r.ratefunc for r in oracle.resp if r isa Nonlinear.PlasmaCumtrapz).rust_handle)
    end
    return (; args, kw, input, linop, rhs, oracle, dt, distance, linear, control)
end

function check_mode_avg(model)
    with_native_library() do
        case = mode_avg_case(model)
        (; input, linop, rhs, oracle, dt, distance, control, linear) = case
        fixed = (; min_dt=dt, max_dt=dt)
        jl = RK45.PreconStepper(oracle, linop, copy(input), 0.0, dt; fixed...)
        @test RK45.step!(jl)
        first = copy(jl.yn)
        stages = map(copy, jl.ks)
        expected = field_at!(jl, distance)
        effect = relative_error(expected, control)
        println("$model response effect=$effect, all nonlinear terms=$(relative_error(expected, linear))")
        # The low-field argon case checks the original controller and
        # kernel wiring. Strong helium isolates the plasma density factor.
        minimum = 1e-4
        if model === :argon
            @test effect < 1e-10
            @test relative_error(expected, linear) > 1e-3
        else
            @test effect > minimum
        end

        with_cuda() do
            @testset "Resident stages and fixed trajectory" begin
                with_device_pair(rhs, linop, input, dt; fixed...) do cpu, gpu
                    for s in (cpu, gpu)
                        initial = native_stage(s)
                        @test maximum(abs, initial) > 100
                        @test relative_error(initial, stages[1]) < 1e-12
                        @test RK45.step!(s)
                        @test s.tn == dt
                        @test relative_error(s.yn, first) < 1e-12
                    end
                    for i in 0:6
                        a, b = native_stage(cpu, i), native_stage(gpu, i)
                        @test relative_error(b, a) < 1e-12
                        @test relative_error(b, stages[i+1]) < 1e-12
                    end
                    cpu_end, gpu_end = field_at!(cpu, distance), field_at!(gpu, distance)
                    @test cpu.tn == gpu.tn == jl.tn
                    @test relative_error(gpu.yn, cpu.yn) < 1e-12
                    @test relative_error(gpu_end, cpu_end) < 1e-12
                    tol = model in (:adk, :ppt) ? 1e-10 : 1e-12
                    @test relative_error(gpu.yn, jl.yn) < tol
                    @test relative_error(gpu_end, expected) < tol
                    @test gpu.err ≈ jl.err rtol=1e-10
                    if model === :argon
                        check_effect(gpu_end, expected, linear, 1e-3)
                    else
                        check_effect(gpu_end, expected, control, minimum)
                    end
                end
            end

            if model !== :ppt
                @testset "Adaptive rejection, retry and propagation" begin
                    reject = model === :argon ? dt : 0.1
                    limit = model === :kerr ? 0.2 : model === :argon ? 0.02 : 0.1
                    with_device_pair(rhs, linop, input, reject; max_dt=limit) do cpu, gpu
                        check_device_retry!(cpu, gpu; controller=model === :adk ? 1e-10 : 1e-11,
                                            attempts=model === :argon ? 1 : model === :adk ? 8 : 5)
                        compare_adaptive!(cpu, gpu, distance)
                    end
                end
            end
            if model === :kerr
                @testset "Embedded fourth-order solution" check_embedded_solution(case, first)
                @testset "Adaptive public saves" check_public_saves(case)
            end
        end
    end
end

function check_embedded_solution(case, extrapolated)
    (; input, linop, rhs, oracle, dt, distance) = case
    opts = (; locextrap=false, min_dt=dt, max_dt=dt)
    new_julia() = RK45.PreconStepper(oracle, linop, copy(input), 0.0, dt; opts...)
    with_device_pair(rhs, linop, input, dt; opts...) do cpu, gpu
        jl = new_julia()
        for s in (jl, cpu, gpu)
            @test RK45.step!(s)
            @test relative_error(RK45.interpolate(s, prevfloat(s.tn)), s.yn) < 1e-13
        end
        @test relative_error(cpu.yn, jl.yn) < 1e-13
        @test relative_error(gpu.yn, jl.yn) < 1e-12
        @test gpu.err ≈ cpu.err rtol=1e-10
        check_effect(gpu.yn, jl.yn, extrapolated, 1e-12)

        # Each Julia interpolation reuses the same scratch field.
        quarter = copy(RK45.interpolate(jl, dt/4))
        for fraction in (0.25, 0.75, 0.25)
            t = fraction*dt
            expected = copy(RK45.interpolate(jl, t))
            @test relative_error(expected, jl.yn) > 1e-12
            fraction == 0.25 && @test expected == quarter
            @test relative_error(RK45.interpolate(cpu, t), expected) < 1e-13
            @test relative_error(RK45.interpolate(gpu, t), expected) < 1e-13
        end

        fresh = device_stepper(:cuda, rhs, linop, gpu.yn, dt; t0=gpu.tn, opts...)
        try
            @test RK45.step!(fresh)
            for i in 2:5
                for s in (jl, cpu, gpu)
                    @test RK45.step!(s)
                end
                @test relative_error(cpu.yn, jl.yn) < 1e-13
                @test relative_error(gpu.yn, jl.yn) < 1e-13
                i == 2 && @test relative_error(gpu.yn, fresh.yn) < 1e-13
            end
        finally
            finalize(fresh._handle)
        end
    end
    with_device_pair(rhs, linop, input, 0.1; locextrap=false) do cpu, gpu
        check_device_retry!(cpu, gpu; attempts=20, retry_tol=1e-13)
    end
    gpu = device_stepper(:cuda, rhs, linop, input, dt; opts...)
    try
        tj, yj, _ = RK45.solve(new_julia(), distance; output=true, outputN=21)
        tg, yg, _ = RK45.solve(gpu, distance; output=true, outputN=21)
        @test tj == tg == range(0.0, distance; length=21)
        @test size(yg) == size(yj) == (length(input), 21)
        for i in eachindex(tj)
            @test relative_error(yg[:, i], yj[:, i]) < 1e-6
        end
    finally
        finalize(gpu._handle)
    end
end

function check_public_saves(case)
    (; args, kw, distance, input) = case
    run() = prop_capillary(args...; kw..., kerr=true, plasma=false, saveN=11)
    oracle = observed_solve(run, RK45.PreconStepper; native="0")
    result = observed_solve(RK45.RustNativeStepper; native="1") do
        withenv(run, "AMALTHEA_USE_RUST_CUDA_NATIVE" => "1", "AMALTHEA_NATIVE_GPU" => "on")
    end
    @test result["z"] == oracle["z"]
    @test result["z"] ≈ range(0, distance; length=11)
    @test size(result["Eω"]) == size(oracle["Eω"]) == (length(input), 11)
    for i in 1:11
        @test relative_error(result["Eω"][:, i], oracle["Eω"][:, i]) < 1e-6
    end
end
