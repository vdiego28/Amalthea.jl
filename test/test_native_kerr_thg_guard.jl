using TestItems

@testitem "Native-Rust Kerr thg-variant guard (Kerr_field_nothg/Kerr_env_thg rejected)" tags=[:rust] begin
    using Amalthea
    import Amalthea: Grid, Fields, LinearOps, PhysData, Nonlinear, Capillary
    include("native_comparison.jl")

    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        # A tuple of modes creates TransModal, even for one mode. The public
        # mode-averaged fallback is covered in test_native_phase8.jl.
        gas = :Ar
        pres = 1.0
        λ0 = 800e-9
        modes = (Capillary.MarcatiliMode(125e-6, gas, pres),)
        input = Fields.GaussField(; λ0, τfwhm=20e-15, energy=5e-6)
        densityfun(z) = PhysData.density(gas, pres)
        γ3 = PhysData.γ3_gas(gas)
        args = (0.01, λ0, (400e-9, 2000e-9), 0.5e-12)

        @testset "$geometry, reversed THG rejected and default eligible" for geometry in (:real, :env)
            with_backend_defaults() do
                real_grid = geometry === :real
                for reversed in (true, false)
                    grid = real_grid ? Grid.RealGrid(args...) : Grid.EnvGrid(args...; thg=reversed)
                    linop = LinearOps.make_const_linop(grid, modes, grid.referenceλ)
                    response = if real_grid
                        reversed ? Nonlinear.Kerr_field_nothg(γ3, length(grid.to)) : Nonlinear.Kerr_field(γ3)
                    else
                        reversed ? Nonlinear.Kerr_env_thg(γ3, 2π * PhysData.c / λ0, grid.to) : Nonlinear.Kerr_env(γ3)
                    end
                    Eω, transform, _ = with_logger(NullLogger()) do
                        Amalthea.setup(grid, densityfun, (response,), input, modes, :y)
                    end
                    @test transform isa NonlinearRHS.TransModal
                    if reversed
                        check_ineligible("Kerr_field_nothg/Kerr_env_thg") do
                            RK45.RustNativeStepper(transform, linop, copy(Eω), 0.0, 0.001)
                        end
                    else
                        compare_fixed(transform, linop, Eω, grid.zmax, 0.001; rtol=1e-9)
                    end
                end
            end
        end
    end
end
