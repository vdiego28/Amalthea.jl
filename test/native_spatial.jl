# Spatial Kerr fixtures used by the radial and free-space CPU gates.
include("native_comparison.jl")
import Hankel

function spatial_kerr(grid_type, radial; threaded=false, distance=radial ? 0.05 : 0.01)
    λ0 = 800e-9
    grid = grid_type(distance, λ0, (400e-9, 2000e-9), radial ? 0.2e-12 : 0.5e-12)
    pressure = radial ? 1.2 : 1.0
    density = PhysData.density(:Ar, pressure)
    index = PhysData.ref_index_fun(:Ar, pressure)
    γ3 = PhysData.γ3_gas(:Ar)
    responses = grid isa Grid.RealGrid ? (Nonlinear.Kerr_field(γ3),) : (Nonlinear.Kerr_env(γ3),)
    if radial
        space = Hankel.QDHT(1e-3, 32, dim=2)
        normalise = NonlinearRHS.const_norm_radial(grid, space, index)
        beam = Fields.GaussGaussField(; λ0, τfwhm=20e-15, energy=1e-7, w0=150e-6, propz=-0.025)
        dt = 0.001
    else
        # The rectangular grid exposes x/y swaps. Larger transforms
        # exercise multi-threaded FFTW planning in the threading test.
        space = threaded ? Grid.FreeGrid(300e-6, 24, 300e-6, 24) :
                           Grid.FreeGrid(240e-6, 16, 210e-6, 14)
        normalise = NonlinearRHS.const_norm_free(grid, space, index)
        beam = Fields.GaussGaussField(; λ0, τfwhm=20e-15, energy=2e-7, w0=80e-6)
        dt = 0.0005
    end
    linop = LinearOps.make_const_linop(grid, space, index)
    input, rhs, _ = with_logger(NullLogger()) do
        Amalthea.setup(grid, space, z -> density, normalise, responses, beam)
    end
    if radial
        @test rhs isa NonlinearRHS.TransRadial
        @test isnothing(rhs.rust_ht)
        @test size(input) == (length(grid.ω), space.N)
    else
        @test rhs isa NonlinearRHS.TransFree
        @test size(input) == (length(grid.ω), length(space.y), length(space.x))
    end
    @test size(input) == size(linop)
    return (; rhs, linop, input, grid, space, dt)
end

function check_spatial_kerr(grid_type, radial)
    with_backend_defaults() do
        (; rhs, linop, input, grid, space, dt) = spatial_kerr(grid_type, radial)
        @test isnothing(rhs.Et_noise)
        constructor = radial ? NonlinearRHS.TransRadial : NonlinearRHS.TransFree
        @test_throws "Nonlinear noise_field was withdrawn" constructor(
            grid, space, rhs.FT, rhs.resp, rhs.densityfun, rhs.normfun; noise_field=zero(input))
        @testset "Adaptive first step" begin
            jl = RK45.PreconStepper(rhs, linop, copy(input), 0.0, dt)
            ru = RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, dt)
            try
                check_step!(jl, ru; rtol=radial && grid isa Grid.EnvGrid ? 1e-12 : 1e-13)
            finally
                finalize(ru._handle)
            end
        end
        @testset "Fixed trajectory and linear control" begin
            if radial && grid isa Grid.RealGrid
                compare_threads(rhs, linop, input, grid.zmax, dt; rtol=1e-6)
            else
                options = (; min_dt=dt, max_dt=dt)
                jl = RK45.PreconStepper(rhs, linop, copy(input), 0.0, dt; options...)
                ru = RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, dt; options...)
                try
                    result = check_solve!(jl, ru, grid.zmax)
                    check_effect(result.native, result.oracle, input .* exp.(linop .* grid.zmax), 1e-6)
                finally
                    finalize(ru._handle)
                end
            end
        end
    end
end

function check_spatial_plasma(radial)
    with_backend_defaults() do
        grid = Grid.RealGrid(0.02, 800e-9, (150e-9, 2000e-9), 0.5e-12)
        space = radial ? Hankel.QDHT(1.5e-3, 32, dim=2) :
                         Grid.FreeGrid(440e-6, 16, 400e-6, 14)
        density = PhysData.density(:Ar, 1.5)
        index = PhysData.ref_index_fun(:Ar, 1.5)
        linop = LinearOps.make_const_linop(grid, space, index)
        normalise = radial ? NonlinearRHS.const_norm_radial(grid, space, index) :
                             NonlinearRHS.const_norm_free(grid, space, index)
        dt = 0.0005
        function setup(energy, plasma, native)
            withenv("AMALTHEA_USE_RUST_NATIVE" => native,
                    "AMALTHEA_USE_RUST_IONISATION" => native) do
                kerr = Nonlinear.Kerr_field(PhysData.γ3_gas(:Ar))
                responses = if plasma
                    rate = Ionisation.IonRatePPTCached(:Ar, grid.referenceλ)
                    @test isnothing(rate.rust_handle) == (native == "0")
                    (kerr, Nonlinear.PlasmaCumtrapz(grid.to, grid.to, rate,
                                                   PhysData.ionisation_potential(:Ar)))
                else
                    (kerr,)
                end
                beam = Fields.GaussGaussField(; λ0=grid.referenceλ, τfwhm=15e-15,
                                               energy, w0=150e-6, propz=-0.1)
                input, rhs, _ = with_logger(NullLogger()) do
                    Amalthea.setup(grid, space, z -> density, normalise, responses, beam)
                end
                @test rhs isa (radial ? NonlinearRHS.TransRadial : NonlinearRHS.TransFree)
                return input, rhs
            end
        end

        @testset "PPT energy $energy J" for energy in (6e-5, 3e-4)
            input, rhs = setup(energy, true, "1")
            reference, oracle = setup(energy, true, "0")
            @test input == reference
            handle = only(r.ratefunc.rust_handle for r in rhs.resp if r isa Nonlinear.PlasmaCumtrapz)
            @test handle.ptr != C_NULL
            if energy == 6e-5
                jl = RK45.PreconStepper(oracle, linop, copy(input), 0.0, dt)
                ru = RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, dt)
                try
                    @test any(root -> root === handle, ru._gc_roots)
                    GC.gc()
                    check_step!(jl, ru; rtol=1e-12)
                finally
                    finalize(ru._handle)
                end
                opts = (; min_dt=dt, max_dt=dt)
                jl = RK45.PreconStepper(oracle, linop, copy(input), 0.0, dt; opts...)
                ru = RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, dt; opts...)
                try
                    check_solve!(jl, ru, grid.zmax)
                finally
                    finalize(ru._handle)
                end
            else
                # The missing density factor regression needs appreciable
                # ionisation. Exercise worker parity at this same intensity.
                clean, control = setup(energy, false, "0")
                @test clean == input
                if radial
                    compare_threads(rhs, linop, input, grid.zmax, dt; oracle_rhs=oracle,
                                    control, rtol=1e-6)
                else
                    compare_fixed(rhs, linop, input, grid.zmax, dt; oracle_rhs=oracle,
                                  control, step_rtol=1e-12)
                end
            end
            finalize(handle)
            @test handle.ptr == C_NULL
        end
    end
end

function free_profile(p1; energy=2e-5)
    grid = Grid.RealGrid(0.01, 800e-9, (400e-9, 2000e-9), 0.5e-12)
    space = Grid.FreeGrid(240e-6, 16, 210e-6, 14)
    linop, density = LinearOps.make_linop_free_gradient(grid, space, :Ar, grid.zmax, 0.5, p1)
    normalise = NonlinearRHS.norm_free_gradient(grid, space, :Ar, density)
    beam = Fields.GaussGaussField(; λ0=grid.referenceλ, τfwhm=20e-15, energy, w0=80e-6)
    response = (Nonlinear.Kerr_field(PhysData.γ3_gas(:Ar)),)
    input, rhs, _ = with_logger(NullLogger()) do
        Amalthea.setup(grid, space, density, normalise, response, beam)
    end
    @test rhs isa NonlinearRHS.TransFree
    @test linop isa LinearOps.ZDepLinopFree
    @test rhs.normfun isa NonlinearRHS.ZDepNormFree
    @test linop.densf === rhs.densityfun === normalise.densf
    @test linop.gamma == normalise.gamma
    return (; rhs, linop, input, grid, space, dt=0.0005)
end

function check_free_profile()
    with_backend_defaults() do
        case = free_profile(1.5)
        constant = free_profile(0.5)
        (; rhs, grid, space, dt) = case
        @test rhs.densityfun(0.0) < rhs.densityfun(grid.zmax)
        initial = copy(rhs.normfun(0.0))
        @test initial != rhs.normfun(grid.zmax)
        profile_step(case, dt, 1e-9)
        check_spatial_interpolation(case; rtol=1e-9)
        result = compare_profile(case, constant, dt)
        # Distinguish a frozen nonlinear normalisation from a completely
        # missing response while keeping the variable linear operator.
        frozen = NonlinearRHS.TransFree(grid, space, rhs.FT, rhs.resp, rhs.densityfun, z -> initial)
        @testset "$label" for (label, response) in (("No Kerr", zero_response!),
                                                    ("Frozen normalisation", frozen))
            off = profile_reference(case, dt; rhs=response)
            check_effect(result.native, result.oracle, off, 1e-6)
        end
    end
end
