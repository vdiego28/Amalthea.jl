include("native_spatial.jl")
include("cuda_controls.jl")
import LinearAlgebra: I

include("cuda_spatial_setup.jl")

function spatial_weights(grid, rhs)
    (grid.ωwin .* (-im .* grid.ω)) ./ (2 .* rhs.normfun(0.0))
end

function check_spatial_layout(case, cpu, gpu)
    (; input, rhs, grid) = case
    original = native_stage(cpu)
    @test maximum(abs, original) > 1e-10
    @test relative_error(native_stage(gpu), original) < 1e-12
    function probe(field)
        julia = similar(field)
        rhs(julia, field, 0.0)
        a = replace_stage(cpu, field)
        b = replace_stage(gpu, field)
        @test norm(a) > 1e-20
        @test relative_error(a, original) > 1e-4
        @test relative_error(b, a) < 1e-12
        @test relative_error(b, julia) < 1e-12
    end
    nspec = size(input, 1)
    cols = length(input) ÷ nspec
    idx = reshape(1:nspec, :, 1)
    col = reshape(1:cols, 1, :)
    asymmetric = @. (1 + 0.011*col + 0.007*idx) + im*(0.003*col - 0.002*idx)
    probe(input .* reshape(asymmetric, size(input)))
    if grid isa Grid.EnvGrid
        # The upper half of the c2c spectrum cannot be inferred from the
        # lower half. A real FFT path drops this probe entirely.
        high = @. (0.3 + 0.017*idx + 0.021*col) + im*(-0.2 + 0.009*idx - 0.013*col)
        high[1:nspec÷2, :] .= 0
        @test all(iszero, high[1:nspec÷2, :]) && norm(high) > 0
        probe(maximum(abs, input) .* reshape(high, size(input)))
    end
    for s in (cpu, gpu)
        @test relative_error(replace_stage(s, input), original) < 1e-12
    end
    original
end

function check_spatial_replacement(case, cpu, gpu, original)
    (; grid, input, rhs, space) = case
    radial = rhs isa NonlinearRHS.TransRadial
    weights = spatial_weights(grid, rhs)
    kerr = rhs.densityfun(0.0) * PhysData.ε_0 * PhysData.γ3_gas(:Ar)
    if radial
        # Expose a transposed QDHT and interchanged normalization factors.
        n = space.N
        nonsymmetric = Matrix{Float64}(I, n, n)
        for i in 1:n-1
            nonsymmetric[i, i+1] = 0.03 * (i + 1)
        end
        window = 0.8 .+ 0.01 .* collect(0:length(grid.to)-1) ./ length(grid.to)
        multiplier = [1 + 0.02im*sin(0.11*i) for i in eachindex(input)]
        for s in (cpu, gpu)
            @test set_radial(s, grid, nonsymmetric, 1.7, 0.41, window, 1.0, multiplier) == 0
        end
    else
        for s in (cpu, gpu)
            @test set_free(s, grid, ones(length(grid.to)), 0.37, ones(ComplexF64, size(input))) == 0
        end
    end
    changed = replace_stage(cpu, input)
    @test relative_error(changed, original) > 1e-4
    @test relative_error(replace_stage(gpu, input), changed) < 1e-12
    # The device must still use the last valid setup after each failure.
    for missing in (true, false)
        rc = if radial
            set_radial(gpu, grid, Matrix(space.T), space.scaleRK, inv(space.scaleRK),
                       grid.towin, kerr, weights; nr=missing ? space.N : 0, missing_matrix=missing)
        else
            set_free(gpu, grid, grid.towin, kerr, weights;
                     ny=missing ? length(space.y) : 0, missing_real=missing)
        end
        @test rc == -1
        @test relative_error(replace_stage(gpu, input), changed) < 1e-12
    end
    for s in (cpu, gpu)
        if radial
            @test set_radial(s, grid, Matrix(space.T), space.scaleRK, inv(space.scaleRK),
                             grid.towin, kerr, weights) == 0
        else
            @test set_free(s, grid, grid.towin, kerr, weights) == 0
        end
        @test relative_error(replace_stage(s, input), original) < 1e-12
    end
end

function check_cuda_spatial(grid_type, radial)
    with_native_library() do
        case = spatial_kerr(grid_type, radial; distance=radial ? 0.05 : 0.004)
        (; grid, input, rhs, linop, dt) = case
        check_explicit_policy(rhs, linop, length(input))
        opts = (; min_dt=dt, max_dt=dt)
        jl = RK45.PreconStepper(rhs, linop, copy(input), 0.0, dt; opts...)
        @test RK45.step!(jl)
        first = copy(jl.yn)
        expected = field_at!(jl, grid.zmax)
        linear = input .* exp.(linop .* grid.zmax)
        @test relative_error(expected, linear) > 1e-6
        with_cuda() do
            with_device_pair(rhs, linop, input, dt; opts...) do cpu, gpu
                original = check_spatial_layout(case, cpu, gpu)
                @testset "Setup replacement and rollback" begin
                    check_spatial_replacement(case, cpu, gpu, original)
                end
                @testset "Restored field, step and trajectory" begin
                    for s in (cpu, gpu)
                        @test RK45.step!(s)
                        @test relative_error(s.yn, first) < 1e-12
                    end
                    a = field_at!(cpu, grid.zmax)
                    b = field_at!(gpu, grid.zmax)
                    @test cpu.tn == gpu.tn == jl.tn
                    @test relative_error(gpu.yn, cpu.yn) < 1e-12
                    @test relative_error(gpu.yn, jl.yn) < 1e-12
                    @test relative_error(b, a) < 1e-12
                    @test relative_error(b, expected) < 1e-12
                    check_effect(b, expected, linear, 1e-6)
                end
            end
            @testset "Adaptive rejection and automatic recovery" begin
                trial = radial ? 4 .* input : input
                with_device_pair(rhs, linop, trial, 0.1; max_dt=0.2) do cpu, gpu
                    check_device_retry!(cpu, gpu; retry_tol=1e-6)
                    # Carrier phase can amplify even a tiny difference
                    # in the automatically proposed retry time.
                    replay = RK45.PreconStepper(rhs, linop, copy(trial), 0.0, gpu.dt)
                    @test RK45.step!(replay)
                    @test replay.tn == gpu.tn
                    @test relative_error(gpu.yn, replay.yn) < 1e-12
                end
            end
            if !radial
                @testset "Adaptive free-space trajectory" begin
                    with_device_pair(rhs, linop, input, 0.01; max_dt=0.01) do cpu, gpu
                        compare_adaptive!(cpu, gpu, grid.zmax)
                    end
                end
                @testset "Nonfinite trial halves the step" begin
                    overflow = 1e25 .* input
                    with_device_pair(rhs, linop, overflow, 0.1; max_dt=0.2) do cpu, gpu
                        for s in (cpu, gpu)
                            @test !RK45.step!(s)
                            @test !isfinite(s.err)
                            @test isequal(s.yn, overflow)
                            @test s.tn == 0.0 && s.dtn == 0.05
                        end
                    end
                end
            end
        end
    end
end
