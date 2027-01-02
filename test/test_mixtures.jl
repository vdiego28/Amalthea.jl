using TestItems

@testitem "Mixtures" tags=[:io] begin
using Amalthea
import Test: @test, @testset
import LinearAlgebra: norm

@testset "refractive index" begin
    @testset "$gi" for gi in PhysData.gas
        @testset "$Pi bar" for Pi in (0.01, 0.1, 1, 10)
            @testset "$(λi*1e9) nm" for λi in (200e-9, 400e-9, 800e-9, 1600e-9)
                ns = PhysData.ref_index(gi, λi, Pi)
                @test abs(ns - 1) > 1e-8
                @testset "$divisor equal densities" for divisor in 2:5
                    divdens = PhysData.density(gi, Pi)/divisor
                    divP = PhysData.pressure(gi, divdens)
                    gt = ntuple(_ -> gi, divisor)
                    pt = ntuple(_ -> divP, divisor)
                    nm = PhysData.ref_index(gt, λi, pt)
                    nm2 = PhysData.ref_index_fun(gt)(λi, fill(divdens, divisor))
                    # Compare the refractivity itself, even at the lowest pressure.
                    @test nm - 1 ≈ ns - 1 rtol=1e-8
                    @test nm2 - 1 ≈ ns - 1 rtol=1e-8
                end
            end
        end
    end
end

@testset "propagation" begin
    a, L, λ0 = 13e-6, 5e-2, 800e-9
    gas, pressure = :Ar, 5
    grid = Grid.RealGrid(L, λ0, (160e-9, 3000e-9), 0.5e-12)

    function propagate(species, pressures, density, responses)
        mode = Capillary.MarcatiliMode(a, species, pressures; loss=false)
        input = Fields.GaussField(; λ0, τfwhm=30e-15, energy=1e-6)
        linop, βfun!, _, _ = LinearOps.make_const_linop(grid, mode, λ0)
        Eω, transform, FT = Amalthea.setup(grid, density, responses, input,
                                         βfun!, z -> Modes.Aeff(mode; z))
        stats = Stats.default(grid, Eω, mode, linop, transform; gas=species)
        output = Output.MemoryOutput(0, grid.zmax, 201, stats)
        Amalthea.run(Eω, grid, linop, transform, FT, output)
        return output
    end

    # Split number density, accounting for the nonideal pressure relation.
    ρ = PhysData.density(gas, pressure)
    p_half = PhysData.pressure(gas, ρ / 2)
    ρ_half = PhysData.density(gas, p_half)
    γ3 = PhysData.γ3_gas(gas)
    single = propagate(gas, pressure, z -> ρ, (Nonlinear.Kerr_field(γ3),))
    mixture = propagate((gas, gas), (p_half, p_half), z -> [ρ_half, ρ_half],
                        ((Nonlinear.Kerr_field(γ3),), (Nonlinear.Kerr_field(γ3),)))
    linear = propagate(gas, pressure, z -> ρ, (Nonlinear.Kerr_field(0.0),))

    # Statistics follow accepted steps, which can differ between solves.
    one, two = single["stats"], mixture["stats"]
    @test !isempty(one["z"]) && !isempty(two["z"])
    @test size(one["density"]) == (length(one["z"]),)
    @test size(two["density"]) == (2, length(two["z"]))
    @test all(==(ρ), one["density"])
    @test all(d -> isapprox(2d, ρ; rtol=1e-10), two["density"])

    @test mixture["z"] == single["z"] == linear["z"] == collect(range(0, L; length=201))
    reference = single["Eω"][grid.sidx, :]
    split_field = mixture["Eω"][grid.sidx, :]
    control = linear["Eω"][grid.sidx, :]
    @test size(split_field) == size(reference) == size(control) == (count(grid.sidx), 201)
    @test norm(reference[:, 1]) > 0
    @test reference[:, 1] == control[:, 1]
    @test norm(reference[:, end] - reference[:, 1]) > 1e-6 * norm(reference[:, 1])
    effect = norm(reference[:, end] - control[:, end]) / norm(reference[:, end])
    @test isfinite(effect) && effect > 1e-6

    # Check each requested position so one bad save cannot hide in a global norm.
    rel, worst = findmax(norm.(eachcol(split_field - reference)) ./ norm.(eachcol(reference)))
    @info "Split gas relative field error" rel worst effect
    @test rel < 1e-8
end
end
