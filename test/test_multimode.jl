using TestItems

@testitem "Multimode" tags=[:sim_multimode] begin
import Test: @test, @testset

using Amalthea
import LinearAlgebra: norm

@testset "HE11 quadrature" begin
    # The same mode-averaged Kerr trajectory is the reference for both integrals.
    a, gas, pres, λ0 = 13e-6, :Ar, 5, 800e-9
    grid = Grid.RealGrid(5e-2, λ0, (160e-9, 3000e-9), 1e-12)
    mode = Capillary.MarcatiliMode(a, gas, pres; loss=false)
    density = PhysData.density(gas, pres)
    densityfun(z) = density
    responses = (Nonlinear.Kerr_field(PhysData.γ3_gas(gas)),)
    pulse = Fields.GaussField(; λ0, τfwhm=30e-15, energy=1e-6)
    _, energyfunω = Fields.energyfuncs(grid)
    function trajectory(field, transform, FT, linop)
        stats = Stats.collect_stats(grid, field, Stats.ω0(grid), Stats.energy(grid, energyfunω))
        out = Output.MemoryOutput(0, grid.zmax, 201, stats)
        Amalthea.run(field, grid, linop, transform, FT, out; status_period=30)
        @test out["z"] == collect(range(0, grid.zmax; length=201))
        return reshape(abs2.(out["Eω"]), length(grid.ω), 201)
    end
    linop, βfun!, _, _ = LinearOps.make_const_linop(grid, mode, λ0)
    setup = Amalthea.setup(grid, densityfun, responses, pulse, βfun!, z -> Modes.Aeff(mode; z))
    reference = trajectory(setup..., linop)
    # Without Kerr a lossless linear propagation preserves spectral intensities.
    @test norm(reference[:, end] - reference[:, 1]) / norm(reference[:, 1]) > 0.03
    @testset "full=$full" for full in (false, true)
        modes = (mode,)
        modal = Amalthea.setup(grid, densityfun, responses, pulse, modes, :y; full)
        @test modal[2].full == full
        intensity = trajectory(modal..., LinearOps.make_const_linop(grid, modes, λ0))
        relative = norm(intensity - reference)/norm(reference)
        @info "HE11 modal relative intensity error" full relative
        @test relative < 0.003
    end
end

@testset "Full, LP11 vs TM01" begin
    # TM01 and LP11 (which is TM01+HE21) have the same dispersion and a ratio of effective
    # areas of 2/3 -- mode averaged propagation in TM01 with 2/3x Aeff should be identical
    # to full modal propagation in LP11, as long as only Kerr is considered.
    a = 13e-6
    gas = :Ar
    pres = 5
    τ = 30e-15
    λ0 = 800e-9
    energy = 1e-6
    grid = Grid.RealGrid(5e-2, 800e-9, (160e-9, 3000e-9), 0.4e-12)
    m = Capillary.MarcatiliMode(a, gas, pres; kind=:TM, n=0, m=1, loss=false)
    aeff(z) = 2/3*Modes.Aeff(m, z=z) # Aeff of LP11 is 2/3x smaller than that of TM01
    _, energyfunω = Fields.energyfuncs(grid)

    dens0 = PhysData.density(gas, pres)
    densityfun(z) = dens0
    responses = (Nonlinear.Kerr_field(PhysData.γ3_gas(gas)),)
    linop, βfun!, _, _ = LinearOps.make_const_linop(grid, m, λ0)
    inputs = Fields.GaussField(λ0=λ0, τfwhm=τ, energy=energy)
    Eω, transform, FT = Amalthea.setup(
        grid, densityfun, responses, inputs, βfun!, aeff)
    statsfun = Stats.collect_stats(grid, Eω,
                               Stats.ω0(grid),
                               Stats.energy(grid, energyfunω))
    output = Output.MemoryOutput(0, grid.zmax, 201, statsfun)
    Amalthea.run(Eω, grid, linop, transform, FT, output, status_period=5)

    # vertical LP11 double-lobe
    modes = (
        Capillary.MarcatiliMode(a, gas, pres, n=0, m=1, kind=:TM, ϕ=0.0, loss=false),
        Capillary.MarcatiliMode(a, gas, pres, n=2, m=1, kind=:HE, ϕ=-π/4, loss=false),
    )

    field = Fields.GaussField(λ0=λ0, τfwhm=τ, energy=energy/2)
    inputs = ((mode=1, fields=(field,)), (mode=2, fields=(field,)))
    Eω, transform, FT = Amalthea.setup(grid, densityfun, responses, inputs,
                                   modes, :xy; full=true)
    outputf = Output.MemoryOutput(0, grid.zmax, 201, statsfun)
    linop = LinearOps.make_const_linop(grid, modes, λ0)
    Amalthea.run(Eω, grid, linop, transform, FT, outputf, status_period=10)

    Iω = abs2.(output["Eω"])
    Iωf = dropdims(sum(abs2.(outputf["Eω"]); dims=2), dims=2)
    @test norm(Iω[:, end] - Iω[:, 1])/norm(Iω[:, 1]) > 0.006
    relative = norm(Iω - Iωf)/norm(Iω)
    @info "LP11 vs TM01 relative intensity error" relative
    @test relative < 0.0006
end

@testset "FieldInputs" begin
    a = 13e-6
    gas = :Ar
    pres = 5
    τ = 30e-15
    λ0 = 800e-9
    grid = Grid.RealGrid(5e-2, 800e-9, (160e-9, 3000e-9), 1e-12)
    modes = (
         Capillary.MarcatiliMode(a, gas, pres, n=1, m=1, kind=:HE, ϕ=0.0, loss=false),
         Capillary.MarcatiliMode(a, gas, pres, n=1, m=2, kind=:HE, ϕ=0.0, loss=false)
    )
    dens0 = PhysData.density(gas, pres)
    densityfun(z) = dens0
    responses = (Nonlinear.Kerr_field(PhysData.γ3_gas(gas)),)
    inputs = Fields.GaussField(λ0=λ0, τfwhm=τ, energy=1e-6)
    Eω_single, _, _ = Amalthea.setup(grid, densityfun, responses, inputs,
                                modes, :y; full=false)
    inputs = (Fields.GaussField(λ0=λ0, τfwhm=τ, energy=1e-6),)
    Eω_tuple, _, _ = Amalthea.setup(grid, densityfun, responses, inputs,
                                modes, :y; full=false)
    inputs = ((mode=1, fields=(Fields.GaussField(λ0=λ0, τfwhm=τ, energy=1e-6),)),)
    Eω_tuple_of_namedtuples, _, _ = Amalthea.setup(grid, densityfun, responses, inputs,
                                modes, :y; full=false)
    @test size(Eω_single) == (length(grid.ω), 2)
    @test all(iszero, Eω_single[:, 2])
    @test Fields.energyfuncs(grid)[2](Eω_single[:, 1]) ≈ 1e-6
    @test Eω_single ≈ Eω_tuple
    @test Eω_single ≈ Eω_tuple_of_namedtuples
end

@testset "Nonlinear coupling" begin
    a = 125e-6
    gas = :Ar
    pres = 0.167
    flength = 3

    τfwhm = 10e-15
    λ0 = 800e-9
    energy = 150e-6

    # HE11 and LP11 (consisting of HE21 + TM01)
    modes = (
        Capillary.MarcatiliMode(a, gas, pres, n=0, m=1, kind=:TM, ϕ=0.0),
        Capillary.MarcatiliMode(a, gas, pres, n=2, m=1, kind=:HE, ϕ=float(-π/4)),
        Capillary.MarcatiliMode(a, gas, pres, n=1, m=1, kind=:HE, ϕ=float(0.0)),
    )

    grid = Grid.RealGrid(flength, λ0, (160e-9, 3000e-9), 0.4e-12)

    densityfun = let dens0=PhysData.density(gas, pres)
        z -> dens0
    end
    responses = (Nonlinear.Kerr_field(PhysData.γ3_gas(gas)),)

    field = Fields.GaussField(;λ0, τfwhm, energy=energy/2)
    inputs = ((mode=1, fields=(field,)), (mode=2, fields=(field,)))

    Eω, transform, _ = Amalthea.setup(
        grid, densityfun, responses, inputs, modes, :xy; full=true)
    nl = similar(Eω)

    transform(nl, Eω, 0.0);
    # nonlinear polarisation in LP11
    Inl12 = dropdims(sum(abs2.(nl[:, 1:2]); dims=2); dims=2)
    # nonlinear polarisation in HE11
    Inl3 = abs2.(nl[:, 3])
    # LP11 should not couple nonlinearly to HE11
    @test all(iszero, Eω[:, 3])
    @test all(isfinite, nl)
    @test norm(Inl12) > 0
    @test norm(Inl3)/norm(Inl12) < 1e-32
end
end
