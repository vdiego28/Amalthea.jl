include("native_modal.jl")
include("cuda_controls.jl")

function cuda_modal_case(grid_type; full=false, vector=false, raman=false, rotation=false, thg=true)
    gas = raman ? :N2 : :Ar
    modes = vector ? (capillary_mode(; gas, ϕ=π/4),) :
                     (capillary_mode(; gas), capillary_mode(; gas, m=2))
    response = !raman ? :none : grid_type === Grid.EnvGrid ? :env : :field
    case = modal_fixture(modes; grid_type, gas, full, components=vector ? :xy : :y,
                         raman=response, rotation, thg)
    if grid_type === Grid.EnvGrid
        for m in axes(case.input, 2), i in axes(case.input, 1)
            case.input[i, m] *= cis(0.11 + 0.00037*i + 0.17*m)
        end
    end
    if raman
        @test length(Raman.flatten_sdo_oscillators(case.rhs.resp[2].r)) == (rotation ? 49 : 1)
    end
    off = if raman && !vector && grid_type === Grid.RealGrid
        kerr = modal_fixture(modes; gas, full)
        @test kerr.input == case.input && kerr.linop == case.linop
        kerr.rhs
    end
    return (; case..., raman, rotation, off)
end

function modal_stats(s)
    stats = zeros(Csize_t, 3)
    rc = GC.@preserve s ccall((:native_debug_modal_stats, RK45._LIBAMALTHEA_RK45), Cint,
        (Ptr{Cvoid}, Ptr{Csize_t}, Csize_t), s._handle.ptr, stats, length(stats))
    @test rc == 0
    stats
end

function modal_nodes(s, points)
    values = fill(NaN, 2*length(s.yn), size(points, 2))
    function evaluate(n)
        GC.@preserve s ccall((:native_debug_modal_eval_nodes, RK45._LIBAMALTHEA_RK45), Cint,
            (Ptr{Cvoid}, Ptr{Float64}, Csize_t, Ptr{Float64}, Csize_t),
            s._handle.ptr, points, size(points, 2), values, n)
    end
    @test evaluate(length(values)-1) == -1
    @test all(isnan, values)
    @test evaluate(length(values)) == 0
    @test all(isfinite, values)
    return values
end

function check_modal_nodes(case, cpu, gpu)
    (; grid, rhs, input, raman) = case
    env = grid isa Grid.EnvGrid
    radius = 125e-6
    fractions = env ? [0.13, 0.41, 0.77] : raman ? [0.11, 0.37, 0.73, 0.89] : [0.11, 0.37, 0.73]
    angles = env ? [0.2, 0.9, 2.1] : raman ? [0.2, 0.8, 1.7, 2.6] : [0.0, 0.7, 1.8]
    points = reshape(radius .* [0.0; fractions; 1.0], 1, :)
    if rhs.full
        points = vcat(points, reshape([0.0; angles; 0.0], 1, :))
    end
    expected = fill(NaN, 2*length(input), size(points, 2))
    NonlinearRHS.reset!(rhs, input, 0.0)
    NonlinearRHS.pointcalc!(expected, points, rhs)
    a, b = modal_nodes(cpu, points), modal_nodes(gpu, points)
    for v in (expected, a, b)
        @test all(iszero, v[:, 1]) && all(iszero, v[:, end])
        @test norm(v[:, 2] - v[:, 3]) > 1e-20
    end
    tol = raman ? 1e-6 : env ? 5e-8 : 5e-9
    for i in 2:size(points, 2)-1
        @test norm(expected[:, i]) > 1e-20
        @test relative_error(b[:, i], a[:, i]) < tol
        if !raman
            @test relative_error(b[:, i], expected[:, i]) < tol
        end
    end
    if raman
        # Same ADE on both devices above. The independent Julia FFT
        # has a larger method error than the CPU to CUDA difference.
        baseline = similar(expected)
        NonlinearRHS.reset!(case.off, input, 0.0)
        NonlinearRHS.pointcalc!(baseline, points, case.off)
        bound = case.rotation ? 2e-5 : 1e-4
        @test relative_error(b, expected) < bound
        check_effect(b, expected, baseline, bound)
    end
    first = native_stage(cpu)
    @test norm(first) > 1e-20
    @test relative_error(native_stage(gpu), first) < (raman ? 1e-6 : 5e-8)
    println("Modal node error against Julia=$(relative_error(b, expected))")
end

function check_modal_propagation(case, cpu, gpu)
    (; grid, rhs, linop, dt, input, raman) = case
    primary = !rhs.full && rhs.ts.npol == 1
    distance = primary ? grid.zmax : 2dt
    opts = (; min_dt=dt, max_dt=dt)
    jl = RK45.PreconStepper(rhs, linop, copy(input), 0.0, dt; opts...)
    before = modal_stats(gpu)
    check_step!(jl, gpu; backend=:cuda, rtol=raman ? 1e-7 : 1e-10)
    @test RK45.step!(cpu)
    @test relative_error(gpu.yn, cpu.yn) < 1e-9
    expected = field_at!(jl, distance)
    a, b = field_at!(cpu, distance), field_at!(gpu, distance)
    @test cpu.tn == gpu.tn == jl.tn
    @test relative_error(gpu.yn, cpu.yn) < 1e-6
    @test relative_error(b, a) < 1e-6
    @test all(modal_stats(gpu) .> before)  # batches and bytes in each direction
    # The Julia molecular response uses sampled FFT convolution.
    @test relative_error(b, expected) < (raman ? 1.5e-6 : 1e-6)
    inactive = if raman
        field_at!(RK45.PreconStepper(case.off, linop, copy(input), 0.0, dt; opts...), distance)
    else
        input .* exp.(linop .* distance)
    end
    check_effect(b, expected, inactive, raman ? 1.5e-6 : 1e-6)
    if primary && !raman
        @test all(iszero, input[:, 2])
        for field in (cpu.yn, gpu.yn, expected, b)
            @test sum(abs2, field[:, 2]) / sum(abs2, field) > 1e-6
        end
    end
end

function check_modal_half(case)
    (; input, rhs, linop, dt) = case
    high = zero(input)
    half = size(input, 1) ÷ 2
    amp = maximum(abs, input)
    for m in axes(high, 2), i in half+1:size(high, 1)
        high[i, m] = amp * ((0.4 + 0.013*i + 0.09*m) + im*(-0.3 + 0.007*i - 0.04*m))
    end
    @test all(iszero, high[1:half, :]) && norm(high) > 0
    with_device_pair(rhs, linop, high, dt) do cpu, gpu
        a, b = native_stage(cpu), native_stage(gpu)
        @test norm(a) > 1e-20
        @test relative_error(b, a) < 5e-8
    end
end

function check_cuda_modal(grid_type; raman=false)
    with_native_library() do
        if !raman && grid_type === Grid.RealGrid
            @testset "Higher radial orders HE$(n)m" for n in (1, 2)
                modes = ntuple(m -> capillary_mode(; n, m), 4)
                case = modal_fixture(modes)
                with_cuda() do
                    with_device_pair(case.rhs, case.linop, case.input, case.dt) do cpu, gpu
                        check_modal_nodes((; case..., raman=false), cpu, gpu)
                    end
                end
            end
        end
        if raman
            @testset "Raman exclusions" begin
                env = cuda_modal_case(Grid.EnvGrid; raman)
                vector = cuda_modal_case(Grid.RealGrid; raman, vector=true)
                @test !RK45._gpu_kernel_supports(env.rhs, env.linop)
                @test !RK45._gpu_kernel_supports(vector.rhs, vector.linop)
            end
        end
        variants = raman ? ((false, false), (true, false)) :
                           ((false, false), (true, false), (false, true), (true, true))
        @testset "Full=$full vector=$vector" for (full, vector) in variants
            case = cuda_modal_case(grid_type; full, vector, raman, rotation=raman && full, thg=!full)
            (; grid, rhs, input, linop, dt) = case
            check_explicit_policy(rhs, linop, length(input))
            with_cuda() do
                with_device_pair(rhs, linop, input, dt; max_dt=dt, min_dt=dt) do cpu, gpu
                    @testset "Fixed nodes and stages" check_modal_nodes(case, cpu, gpu)
                    @testset "Modal transfer and field" check_modal_propagation(case, cpu, gpu)
                end
                if !full && !vector
                    grid isa Grid.EnvGrid && check_modal_half(case)
                    @testset "Adaptive rejection and accepted retry" begin
                        with_device_pair(rhs, linop, input, 0.1; max_dt=0.1) do cpu, gpu
                            check_device_retry!(cpu, gpu; controller=1e-8, retry_tol=1e-6)
                        end
                    end
                    if grid isa Grid.EnvGrid || raman
                        @testset "Separate adaptive trajectory" begin
                            adaptive = raman ? cuda_modal_case(grid_type; raman, thg=false) : case
                            with_device_pair(adaptive.rhs, adaptive.linop, adaptive.input, 0.01;
                                             max_dt=0.01) do cpu, gpu
                                compare_adaptive!(cpu, gpu, 0.005)
                            end
                        end
                    end
                end
            end
        end
    end
end
