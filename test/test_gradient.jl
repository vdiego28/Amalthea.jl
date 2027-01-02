using TestItems

@testitem "Gradient" tags=[:fields] begin
import Amalthea
import Amalthea: Grid, Capillary, PhysData, Nonlinear, Output, Stats, LinearOps, Modes, Fields
import Test: @test, @testset
import LinearAlgebra: norm

@testset "multi-point" begin
Z = [0, 0.25, 0.5, 1]
P = [0, 1, 0.5, 0]
coren, densityfun = Capillary.gradient(:He, Z, P)
for ii = 1:3
    λ = Z[ii+1] - Z[ii]
    ζ = range(0, λ; length=10)
    z = range(Z[ii], Z[ii+1]; length=10)
    p0, p1 = P[ii], P[ii+1]
    Pζ = @. sqrt(p0^2 + ζ/λ*(p1^2 - p0^2))
    ρζ = PhysData.density.(:He, Pζ)
    ρz = densityfun.(z)
    @test all(isapprox.(ρζ, ρz, rtol=1e-10))
end
end

@testset "$GridType pressure profiles" for GridType in (Grid.RealGrid, Grid.EnvGrid)
    a, gas, pres, λ0, L = 13e-6, :Ar, 5, 800e-9, 5e-2
    grid = GridType(L, λ0, (160e-9, 3000e-9), 0.5e-12)
    inputs = Fields.GaussField(; λ0, τfwhm=30e-15, energy=1e-6)
    kerr = GridType === Grid.RealGrid ? Nonlinear.Kerr_field : Nonlinear.Kerr_env
    _, energyfunω = Fields.energyfuncs(grid)
    function propagate(profile)
        if isnothing(profile)
            density = PhysData.density(gas, pres)
            densityfun = z -> density
            mode = Capillary.MarcatiliMode(a, gas, pres; loss=false)
            linop, βfun!, _, _ = LinearOps.make_const_linop(grid, mode, λ0)
        else
            coren, densityfun = Capillary.gradient(gas, profile...)
            mode = Capillary.MarcatiliMode(a, coren; loss=false)
            linop, βfun! = LinearOps.make_linop(grid, mode, λ0)
        end
        Eω, transform, FT = Amalthea.setup(
            grid, densityfun, (kerr(PhysData.γ3_gas(gas)),), inputs, βfun!, z -> Modes.Aeff(mode; z))
        stats = Stats.collect_stats(grid, Eω, Stats.ω0(grid), Stats.energy(grid, energyfunω))
        output = Output.MemoryOutput(0, L, 201, stats)
        Amalthea.run(Eω, grid, linop, transform, FT, output; status_period=10)
        @test output["z"] == collect(range(0, L; length=201))
        return output["Eω"][grid.sidx, :]
    end

    reference = propagate(nothing)
    @test norm(reference[:, end] - reference[:, 1]) > 1e-3 * norm(reference[:, 1])
    # The analytic β₁(z) and precomputed finite-difference β₁ have a real
    # phase difference (see BETA1_ANALYTIC.md). A 256-bit derivative once
    # inflated this by ~500×. Preserve both bounds across the 201 saves.
    limit = GridType === Grid.RealGrid ? 1e-3 : 1e-7
    @testset "profile $profile" for profile in ((L, pres, pres), ([0, L], [pres, pres]))
        rel = norm(propagate(profile) - reference) / norm(reference)
        @info "Flat gradient relative field error" GridType profile rel
        @test rel < limit
    end
end

end

@testitem "Capillary setup shares one gradient per fill" tags=[:fields] begin
    import Amalthea: Interface, Capillary, PhysData
    import Test: @test

    L, a, T = 0.02, 125e-6, 310.0
    ω = PhysData.wlfreq(800e-9)
    build(modes, pressure, both=false) =
        Interface.make_modes_density(modes, L, a, :Ar, pressure, T, :full, true, both)

    for (modes, pressure, both) in ((2, (4.0, 2.0), false),
                                   ((:HE11, :HE12), ([0., L/2, L], [2., 4., 3.]), true))
        ms, density = build(modes, pressure, both)
        ref, ρ = first(pressure) isa Number ? Capillary.gradient(:Ar, L, pressure...; T) :
                                              Capillary.gradient(:Ar, pressure...; T)
        @test length(ms) == (both ? 4 : 2)
        @test all(m -> m.coren.densf === density, ms)
        @test all(m -> m.coren.dspl === first(ms).coren.dspl, ms)
        @test density(0.) != density(L/2)
        for z in (0., 0.2L, L/2, 0.8L, L)
            @test density(z) == ρ(z)
            @test all(m -> m.coren(ω; z) == ref(ω; z), ms)
        end
        other, _ = build(:HE11, pressure)
        @test other.coren.dspl !== first(ms).coren.dspl
    end

    supplied = Capillary.MarcatiliMode(a, :He, 1.)
    mode, density = build(supplied, (2., 4.))
    @test mode === supplied
    @test density(L) ≈ PhysData.density(:Ar, 4., T)
    mode, constant = build(:HE11, 2.)
    @test !(mode.coren isa Capillary.GradedCoreIndex)
    @test constant(0.) == constant(L) == PhysData.density(:Ar, 2., T)
end
