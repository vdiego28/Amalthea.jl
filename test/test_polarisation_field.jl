using TestItems

@testitem "Polarisation_field" tags=[:sim_multimode] begin
    include("modal_polarisation.jl")

    @testset "Linear" begin
        check_linear_polarisation(Grid.RealGrid(5e-2, 800e-9, (160e-9, 3000e-9), 1e-12))
    end

    @testset "Linear, LP11" begin
        a, pressure, τfwhm, energy = 125e-6, 0.167, 10e-15, 150e-6
        grid = Grid.RealGrid(5e-2, 800e-9, (160e-9, 3000e-9), 1e-12)
        modes(ϕ) = (Capillary.MarcatiliMode(a, :Ar, pressure; n=0, m=1, kind=:TM, loss=false),
                    Capillary.MarcatiliMode(a, :Ar, pressure; n=2, m=1, kind=:HE, ϕ, loss=false))
        first = polarised_run(grid, modes(π/4), :xy, pressure, τfwhm, energy; stats_components=:y)
        rotated = polarised_run(grid, modes(-π/4), :xy, pressure, τfwhm, energy)
        compare_rotations(first, rotated)
    end
end
