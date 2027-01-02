using TestItems

@testitem "Polarisation_env" tags=[:sim_multimode] begin
    include("modal_polarisation.jl")

    @testset "Linear" begin
        check_linear_polarisation(Grid.EnvGrid(5e-2, 800e-9, (160e-9, 3000e-9), 1e-12))
    end
end
