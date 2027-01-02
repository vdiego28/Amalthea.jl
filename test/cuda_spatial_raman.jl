include("native_raman.jl")
include("cuda_controls.jl")
include("cuda_spatial_setup.jl")
import LinearAlgebra: I

function set_molecular_response(s, case, thg)
    lines = Raman.flatten_sdo_oscillators(case.rr)
    frequencies = Float64[r.Ω for r in lines]
    widths = Float64[inv(r.τ2ρ(case.density)) for r in lines]
    strengths = Float64[r.K for r in lines]
    GC.@preserve s ccall((:native_set_raman_params, RK45._LIBAMALTHEA_RK45), Cint,
        (Ptr{Cvoid}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Csize_t, Float64, Float64, Cint),
        s._handle.ptr, frequencies, widths, strengths, length(lines),
        case.rhs.resp[2].dt, case.density, thg)
end

function check_raman_columns(case, cpu, gpu)
    (; input, grid) = case
    envelope = grid isa Grid.EnvGrid
    n = size(input, 2)
    field = zero(input)
    field[1, 1] = envelope ? 2e14 + 1e14im : 2e14
    envelope && (field[1, 2] = 1e14 - 0.5e14im)
    for s in (cpu, gpu)
        @test set_radial(s, grid, Matrix{Float64}(I, n, n), 1.0, 1.0,
                         ones(length(grid.to)), 0.0, ones(ComplexF64, size(field))) == 0
        @test set_molecular_response(s, case, envelope) == 0
    end
    a, b = replace_stage(cpu, field), replace_stage(gpu, field)
    @test relative_error(b, a) < 1e-10
    active = envelope ? 2 : 1
    for col in 1:active
        @test maximum(abs, b[:, col]) > 1e-12
        @test relative_error(b[:, col], a[:, col]) < 1e-10
    end
    @test maximum(abs, b[:, active+1:end]) < 1e-12
    # Move the signal to the other end. No preceding series may leak.
    shifted = replace_stage(gpu, circshift(field, (0, -active)))
    @test maximum(abs, shifted[:, 1:end-active]) < 1e-12
    @test relative_error(shifted[:, end-active+1:end], a[:, 1:active]) < 1e-10
end

function check_free_raman_exclusions(case)
    (; grid, rhs, linop, rr) = case
    @test length(rhs.xygrid.x) != length(rhs.xygrid.y)
    @test size(case.input) == (length(grid.ω), length(rhs.xygrid.y), length(rhs.xygrid.x))
    incompatible(resp) = NonlinearRHS.TransFree(grid, rhs.xygrid, rhs.FT, resp, rhs.densityfun, rhs.normfun)
    mismatch = incompatible((rhs.resp[1], Nonlinear.RamanPolarEnv(grid.to, rr)))
    @test !RK45._gpu_kernel_supports(mismatch, linop)
    adk = Ionisation.IonRateADK(:N2)
    plasma = Nonlinear.PlasmaCumtrapz(grid.to, grid.to, adk, PhysData.ionisation_potential(:N2))
    mixed = incompatible((rhs.resp..., plasma))
    @test !RK45._gpu_kernel_supports(mixed, linop)
end

function check_raman_spatial_field(case, cpu, gpu, vibration, radial)
    (; input, rhs, linop, grid, off) = case
    initial = native_stage(cpu)
    @test maximum(abs, initial) > 1e-12
    @test relative_error(native_stage(gpu), initial) < 1e-10
    if !radial
        probe = copy(input)
        for (i, x) in enumerate(input)
            c, k = fldmod1(i, size(input, 1))
            probe[i] = x * (1 + 0.0003*c + 0.0001*k + im*(0.0004*c - 0.0001*k))
        end
        a, b = replace_stage(cpu, probe), replace_stage(gpu, probe)
        @test relative_error(a, initial) > 1e-4
        @test relative_error(b, a) < 1e-8
        for s in (cpu, gpu)
            @test relative_error(replace_stage(s, input), initial) < 1e-10
        end
    end
    dt = cpu.dtn
    julia(f) = RK45.PreconStepper(f, linop, copy(input), 0.0, dt; min_dt=dt, max_dt=dt)
    jl = julia(rhs)
    check_step!(jl, gpu; rtol=1e-6, backend=:cuda)
    if !vibration
        # At this accepted endpoint no interpolation is needed. A CPU
        # resident stepper in a CUDA process may itself use device ADE
        # for each column. Use Julia FFT for the independent step.
        control = julia(off)
        @test RK45.step!(control)
        @test control.tn == jl.tn == dt
        check_effect(gpu.yn, jl.yn, control.yn, 1e-6)
        return
    end
    distance = grid.zmax
    @test RK45.step!(cpu)
    @test relative_error(gpu.yn, cpu.yn) < 1e-10
    expected = field_at!(jl, distance)
    a, b = field_at!(cpu, distance), field_at!(gpu, distance)
    @test jl.tn == cpu.tn == gpu.tn
    @test relative_error(gpu.yn, cpu.yn) < 1e-6
    @test relative_error(b, a) < 1e-6
    println("Spatial Raman error=$(relative_error(b, expected))")
    @test relative_error(b, expected) < 1e-6
    control = field_at!(julia(off), distance)
    check_effect(b, expected, control, 1e-6)
    @test relative_error(a, control) > 1e-6
end

function check_cuda_spatial_raman(grid_type, geometry)
    env, radial = grid_type === Grid.EnvGrid, geometry === :radial
    dt = env ? 0.0005 : 0.002
    families = radial ? (1, 49) : (1, 49, 50)
    with_native_library() do
        # Share the projection, light field and the no-Raman reference.
        base = molecular_fixture(grid_type, geometry)
        if !radial
            check_free_raman_exclusions(base)
        end
        @testset "$n lines, thg=$thg" for n in families, thg in (env ? (true,) : (true, false))
            rr = n == 1 ? base.rr : Raman.raman_response(base.grid.to, :N2;
                                                          rotation=true, vibration=n == 50)
            @test length(Raman.flatten_sdo_oscillators(rr)) == n
            input, rhs = n == 1 && thg ? (base.input, base.rhs) : base.build(rr, thg)
            @test input == base.input
            if !env
                @test rhs.resp[2].thg == thg
            end
            case = (; base..., rr, rhs)
            check_explicit_policy(rhs, base.linop, length(input))
            with_cuda() do
                with_device_pair(rhs, base.linop, input, dt; min_dt=dt, max_dt=dt) do cpu, gpu
                    n == 50 && check_combined_lines(case, gpu, thg)
                    check_raman_spatial_field(case, cpu, gpu, n == 1, radial)
                    if n == 1 && radial && thg
                        check_raman_columns(case, cpu, gpu)
                    end
                end
                if n == 1 && (env || !thg)
                    with_device_pair(rhs, base.linop, input, 0.1; max_dt=0.1) do cpu, gpu
                        check_device_retry!(cpu, gpu; retry_tol=1e-9,
                                            retry_error=env ? 1e-8 : 1e-10)
                        if env
                            step = gpu.tn
                            replay = device_stepper(:cpu, rhs, base.linop, input, step;
                                                    min_dt=step, max_dt=step)
                            try
                                @test RK45.step!(replay)
                                @test replay.tn == gpu.tn
                                err = relative_error(gpu.yn, replay.yn)
                                println("Envelope retry at matched distance error=$err")
                                @test err < 1e-12
                            finally
                                finalize(replay._handle)
                            end
                        end
                    end
                end
            end
        end
    end
end
