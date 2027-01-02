include("cuda_spatial.jl")
import FFTW

function spatial_plasma_case(radial, adk)
    gas, pressure = adk ? (:He, 1.0) : (:Ar, 1.5)
    λ0 = 800e-9
    λlims = (150e-9, adk ? 4e-6 : 2e-6)
    grid = Grid.RealGrid(0.02, λ0, λlims, 500e-15)
    space = radial ? Hankel.QDHT(1.5e-3, 32, dim=2) : Grid.FreeGrid(440e-6, 16, 400e-6, 14)
    density = PhysData.density(gas, pressure)
    index = PhysData.ref_index_fun(gas, pressure)
    γ3 = PhysData.γ3_gas(gas)
    ip = PhysData.ionisation_potential(gas)
    normalise = radial ? NonlinearRHS.const_norm_radial(grid, space, index) :
                         NonlinearRHS.const_norm_free(grid, space, index)
    linop = LinearOps.make_const_linop(grid, space, index)
    dt = adk && radial ? 0.005 : 0.0005
    launch(energy) = Fields.GaussGaussField(; λ0, τfwhm=adk ? 30e-15 : 15e-15, energy,
                                             w0=adk && radial ? 125e-6 : 150e-6, propz=-0.1)
    function setup(energy, native; active=true)
        withenv("AMALTHEA_USE_RUST_NATIVE" => native, "AMALTHEA_USE_RUST_IONISATION" => native) do
            kerr = Nonlinear.Kerr_field(γ3)
            responses = if active
                rate = adk ? Ionisation.IonRateADK(gas) : Ionisation.IonRatePPTCached(gas, λ0)
                @test isnothing(rate.rust_handle) == (native == "0")
                (kerr, Nonlinear.PlasmaCumtrapz(grid.to, grid.to, rate, ip))
            else
                (kerr,)
            end
            with_logger(NullLogger()) do
                Amalthea.setup(grid, space, z -> density, normalise, responses, launch(energy))
            end
        end
    end
    energy = adk ? 1.6e-3 : 6e-5
    strong_energy = adk ? (radial ? 3e-3 : 1e-2) : 3e-4
    input, rhs, _ = setup(energy, "1")
    reference, oracle, _ = setup(energy, "0")
    strong, control, _ = setup(strong_energy, "0"; active=false)
    @test input == reference
    @test size(input) == size(strong) == size(linop)
    @test rhs isa (radial ? NonlinearRHS.TransRadial : NonlinearRHS.TransFree)
    @test strong ≈ input .* sqrt(strong_energy/energy) rtol=1e-13
    plasma = only(r for r in rhs.resp if r isa Nonlinear.PlasmaCumtrapz)
    @test plasma.ratefunc.rust_handle.ptr != C_NULL
    check_explicit_policy(rhs, linop, length(input))

    if adk
        rate = plasma.ratefunc
        @test rate.threshold && !rate.cycle_average
        if radial
            for field in (0.0, 0.99 * rate.thr, prevfloat(rate.thr), NaN)
                @test rate(field) == 0.0
            end
            @test rate(rate.thr) == rate(-rate.thr) > 0.0
        else
            unthresholded = Ionisation.IonRateADK(gas; threshold=false)
            rejected = Nonlinear.PlasmaCumtrapz(grid.to, grid.to, unthresholded, ip)
            unsupported = NonlinearRHS.TransFree(grid, space, rhs.FT, (rhs.resp[1], rejected),
                                                  rhs.densityfun, normalise)
            @test !RK45._gpu_kernel_supports(unsupported, linop)
        end
    elseif !radial
        env = Grid.EnvGrid(grid.zmax, λ0, λlims, 500e-15)
        norm_env = NonlinearRHS.const_norm_free(env, space, index)
        lin_env = LinearOps.make_const_linop(env, space, index)
        kerr_env = Nonlinear.Kerr_env(γ3)
        _, supported, _ = with_logger(NullLogger()) do
            Amalthea.setup(env, space, rhs.densityfun, norm_env, (kerr_env,), launch(energy))
        end
        @test RK45._gpu_kernel_supports(supported, lin_env)
        rejected = Nonlinear.PlasmaCumtrapz(env.to, env.to, plasma.ratefunc, ip)
        unsupported = NonlinearRHS.TransFree(env, space, supported.FT, (kerr_env, rejected),
                                               rhs.densityfun, norm_env)
        @test !RK45._gpu_kernel_supports(unsupported, lin_env)
    end
    return (; input, strong, rhs, oracle, control, plasma, grid, space, linop, dt, radial, adk, density)
end

function set_plasma(s, case; rate=case.plasma.ratefunc, missing=false, dt=case.plasma.δt)
    (; plasma, density) = case
    handle = rate.rust_handle
    ptr = missing ? C_NULL : handle.ptr
    GC.@preserve s handle begin
        if rate isa Ionisation.IonRateADK
            ccall((:native_set_plasma_params_adk, RK45._LIBAMALTHEA_RK45), Cint,
                  (Ptr{Cvoid}, Ptr{Cvoid}, Float64, Float64, Float64, Float64, Float64),
                  s._handle.ptr, ptr, plasma.ionpot, PhysData.e_ratio, plasma.preionfrac, dt, density)
        else
            ccall((:native_set_plasma_params, RK45._LIBAMALTHEA_RK45), Cint,
                  (Ptr{Cvoid}, Ptr{Cvoid}, Float64, Float64, Float64, Float64, Float64),
                  s._handle.ptr, ptr, plasma.ionpot, PhysData.e_ratio, plasma.preionfrac, dt, density)
        end
    end
end

function plasma_only!(s, case)
    (; grid, radial, space, input) = case
    window, weights = ones(length(grid.to)), ones(ComplexF64, size(input))
    if radial
        @test set_radial(s, grid, Matrix{Float64}(I, space.N, space.N),
                         1.0, 1.0, window, 0.0, weights) == 0
    else
        @test set_free(s, grid, window, 0.0, weights) == 0
    end
end

function check_plasma_columns(case, cpu, gpu)
    (; radial, adk, grid, input, plasma) = case
    for s in (cpu, gpu)
        plasma_only!(s, case)
        @test set_plasma(s, case) == 0
    end
    field = zero(input)
    nt = length(grid.t)
    if radial && adk
        field[1, 1:4] .= nt * plasma.ratefunc.thr .* (0.0, 0.5, 1.5, 4.0)
    elseif radial
        field[1, 1] = 1e15
    else
        # A constant time trace has only the DC bin. One high-field
        # site and one subthreshold site are deliberately off axis.
        sites = zeros(size(field)[2:3])
        sites[4] = adk ? 1000 * plasma.ratefunc.thr : 1e15/nt
        adk && (sites[2] = 0.5 * plasma.ratefunc.thr)
        field[1, :, :] .= nt .* FFTW.fft(sites)
    end
    a, b = replace_stage(cpu, field), replace_stage(gpu, field)
    @test norm(a) > 0 && all(isfinite, b)
    @test relative_error(b, a) < (radial ? (adk ? 1e-11 : 1e-12) : 1e-10)
    if radial
        @test maximum(abs, b[:, 5:end]) < 1e-12
        if adk
            @test maximum(abs, b[:, 1:2]) < 1e-12
            @test maximum(abs, b[:, 4]) > maximum(abs, b[:, 3]) > 0
            off = device_stepper(:cpu, case.control, case.linop, input, case.dt)
            try
                plasma_only!(off, case)
                @test all(iszero, replace_stage(off, field))
            finally
                finalize(off._handle)
            end
        else
            @test maximum(abs, b[:, 1]) > 1e-20
            @test maximum(abs, b[:, 2:4]) < 1e-12
        end
    else
        # Return to spatial coordinates before irfft. Imposing Hermitian
        # symmetry first would mirror the active site into a second column.
        spatial = FFTW.ifft(b, (2, 3))
        traces = FFTW.irfft(spatial, nt, 1)
        peaks = vec(maximum(abs, traces; dims=1))
        @test peaks[4] > 1e-8
        @test findall(>(1e-8), peaks) == [4]
        println("Active/free background ratio=$(peaks[4] / maximum(peaks[eachindex(peaks) .!= 4]))")
    end

    # A cached stage could survive even if the failed setter silently
    # discarded the active plasma. Change the input and force evaluation.
    alternate = radial ? circshift(field, (0, 1)) : 0.87 .* field
    reference = replace_stage(cpu, alternate)
    @test relative_error(reference, a) > 1e-4
    for bad in ((; missing=true), (; dt=NaN))
        @test set_plasma(gpu, case; bad...) == -2
        @test relative_error(replace_stage(gpu, alternate), reference) < 1e-10
        @test relative_error(replace_stage(gpu, field), a) < 1e-10
    end

    if radial && adk
        ppt = Ionisation.IonRatePPTCached(:He, grid.referenceλ)
        for s in (cpu, gpu)
            push!(s._gc_roots, ppt.rust_handle)
            @test set_plasma(s, case; rate=ppt) == 0
        end
        probe = zero(input)
        probe[1, 3] = nt * 9e10
        expected = replace_stage(cpu, probe)
        @test norm(expected) > 0
        @test relative_error(replace_stage(gpu, probe), expected) < 1e-10
        @test set_plasma(gpu, case; missing=true) == -2
        @test relative_error(replace_stage(gpu, probe), expected) < 1e-10
        @test set_plasma(gpu, case) == 0
        @test relative_error(replace_stage(gpu, probe), expected) > 1e-4
    end
end

function plasma_trajectory(case, strength)
    (; grid, rhs, oracle, linop, dt, adk, radial) = case
    field = strength === :standard ? case.input :
            strength === :five_mJ ? sqrt(5/3) .* case.strong : case.strong
    opts = (; min_dt=dt, max_dt=dt)
    jl = RK45.PreconStepper(oracle, linop, copy(field), 0.0, dt; opts...)
    with_device_pair(rhs, linop, field, dt; opts...) do cpu, gpu
        initial = native_stage(cpu)
        @test maximum(abs, initial) > 1e-10
        @test relative_error(native_stage(gpu), initial) < 1e-10
        @test relative_error(initial, jl.ks[1]) < 1e-10
        if !radial && strength === :standard
            probe = copy(field)
            for (i, x) in enumerate(probe)
                c, k = fldmod1(i, size(field, 1))
                probe[i] = x * (1 + 0.0003*c + 0.0001*k + im*(0.0004*c - 0.0001*k))
            end
            a, b = replace_stage(cpu, probe), replace_stage(gpu, probe)
            @test relative_error(a, initial) > 1e-4
            @test relative_error(a, b) < 1e-8
            for s in (cpu, gpu)
                @test relative_error(replace_stage(s, field), initial) < 1e-10
            end
        end
        check_step!(jl, gpu; backend=:cuda, rtol=1e-10)
        @test RK45.step!(cpu)
        @test relative_error(gpu.yn, cpu.yn) < 1e-10
        expected = field_at!(jl, grid.zmax)
        a, b = field_at!(cpu, grid.zmax), field_at!(gpu, grid.zmax)
        @test cpu.tn == gpu.tn == jl.tn
        @test relative_error(gpu.yn, cpu.yn) < 1e-10
        @test relative_error(gpu.yn, jl.yn) < 1e-10
        @test relative_error(b, a) < 1e-10
        @test relative_error(b, expected) < 1e-10
        println("Plasma trajectory error=$(relative_error(b, expected))")
        if strength !== :standard
            off = RK45.PreconStepper(case.control, linop, copy(field), 0.0, dt; opts...)
            floor = radial && adk && strength === :strong ? 1e-8 : 1e-6
            check_effect(b, expected, field_at!(off, grid.zmax), floor)
        end
    end
end

function check_cuda_plasma(radial, adk)
    with_native_library() do
        case = spatial_plasma_case(radial, adk)
        (; rhs, linop, input, dt) = case
        try
            with_cuda() do
                @testset "Isolated columns and rejected replacement" begin
                    with_device_pair(rhs, linop, input, dt) do cpu, gpu
                        check_plasma_columns(case, cpu, gpu)
                    end
                end
                launches = radial && adk ? (:standard, :strong, :five_mJ) : (:standard, :strong)
                @testset "Fixed propagation $strength" for strength in launches
                    plasma_trajectory(case, strength)
                end
                @testset "Adaptive rejection and recovery" begin
                    with_device_pair(rhs, linop, input, 0.1; max_dt=0.2) do cpu, gpu
                        check_device_retry!(cpu, gpu)
                    end
                    if !radial
                        with_device_pair(rhs, linop, input, 0.01; max_dt=0.01) do cpu, gpu
                            compare_adaptive!(cpu, gpu, case.grid.zmax)
                        end
                    end
                end
            end
        finally
            finalize(case.plasma.ratefunc.rust_handle)
        end
    end
end
