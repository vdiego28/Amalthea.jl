using TestItems

@testitem "Rust Zeisberger dispersion equivalence" tags=[:rust] begin
    using Amalthea
    include("dispersion_comparison.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        grid = Grid.RealGrid(0.2, 800e-9, (200e-9, 3000e-9), 1e-12)
        @testset "$kind, loss=$loss" for (kind, loss) in (
                (:HE, true), (:TE, true), (:TM, true), (:HE, false), (:HE, 0.5))
            mode = Antiresonant.ZeisbergerMode(150e-6, :He, 1.0; kind,
                n=kind === :HE ? 1 : 0, m=1, wallthickness=550e-9, loss)
            check_dispersion(mode, grid, Antiresonant.RustZeisbergerHandle; loss)
        end
        @testset "Reuse and invalidate the shared index and beta cache" begin
            check_dispersion_cache(grid) do mode
                Antiresonant.ZeisbergerMode(mode; wallthickness=550e-9)
            end
        end
    end
end

@testitem "Rust MarcatiliMode dispersion equivalence" tags=[:rust] begin
    using Amalthea
    include("dispersion_comparison.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        grid = Grid.RealGrid(0.2, 800e-9, (200e-9, 3000e-9), 1e-12)
        @testset "$kind, $model, loss=$loss" for (kind, model, loss) in (
                (:HE, :full, true), (:HE, :full, false), (:HE, :reduced, true),
                (:HE, :reduced, false), (:TE, :full, true), (:TM, :full, true))
            mode = Capillary.MarcatiliMode(125e-6, :He, 1.0; kind,
                n=kind === :HE ? 1 : 0, m=1, model, loss)
            check_dispersion(mode, grid, Capillary.RustMarcatiliHandle; loss)
            if model === :reduced
                modes = (mode, Capillary.MarcatiliMode(125e-6, :He, 1.0; model, loss, m=2))
                fixed = LinearOps.make_const_linop(grid, modes, grid.referenceλ)
                op = similar(fixed)
                LinearOps.make_linop(grid, modes, grid.referenceλ)(op, 0.0)
                @test real.(op) ≈ real.(fixed) rtol=1e-13
            end
        end
        @testset "Reuse and invalidate the shared index and beta cache" begin
            check_dispersion_cache(identity, grid)
        end
    end
end
