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

@testset "field" begin
a = 13e-6
gas = :Ar
pres = 5
τ = 30e-15
λ0 = 800e-9
L = 5e-2

# Common setup
grid = Grid.RealGrid(L, λ0, (160e-9, 3000e-9), 0.5e-12)
inputs = Fields.GaussField(λ0=λ0, τfwhm=τ, energy=1e-6)
responses = (Nonlinear.Kerr_field(PhysData.γ3_gas(gas)),)

# Constant
dens0 = PhysData.density(gas, pres)
dens(z) = dens0
m = Capillary.MarcatiliMode(a, gas, pres, loss=false)
aeff(z) = Modes.Aeff(m, z=z)
_, energyfunω = Fields.energyfuncs(grid)
linop, βfun!, _, _ = LinearOps.make_const_linop(grid, m, λ0)
Eω, transform, FT = Amalthea.setup(
    grid, dens, responses, inputs, βfun!, aeff)
statsfun = Stats.collect_stats(grid, Eω,
                               Stats.ω0(grid),
                               Stats.energy(grid, energyfunω))
output_const = Output.MemoryOutput(0, grid.zmax, 201, statsfun)
Amalthea.run(Eω, grid, linop, transform, FT, output_const, status_period=10)

# Gradient
coren, densityfun = Capillary.gradient(gas, L, pres, pres)
m = Capillary.MarcatiliMode(a, coren, loss=false)
aeff(z) = Modes.Aeff(m, z=z)
_, energyfunω = Fields.energyfuncs(grid)
linop, βfun! = LinearOps.make_linop(grid, m, λ0)
Eω, transform, FT = Amalthea.setup(
    grid, densityfun, responses, inputs, βfun!, aeff)
statsfun = Stats.collect_stats(grid, Eω,
                               Stats.ω0(grid),
                               Stats.energy(grid, energyfunω))
output_grad = Output.MemoryOutput(0, grid.zmax, 201, statsfun)
Amalthea.run(Eω, grid, linop, transform, FT, output_grad, status_period=10)

# Gradient array
coren, densityfun = Capillary.gradient(gas, [0,L], [pres, pres]);
m = Capillary.MarcatiliMode(a, coren, loss=false)
aeff(z) = Modes.Aeff(m, z=z)
_, energyfunω = Fields.energyfuncs(grid)
linop, βfun! = LinearOps.make_linop(grid, m, λ0)
Eω, transform, FT = Amalthea.setup(
    grid, densityfun, responses, inputs, βfun!, aeff)
statsfun = Stats.collect_stats(grid, Eω,
                               Stats.ω0(grid),
                               Stats.energy(grid, energyfunω))
output_grad_array = Output.MemoryOutput(0, grid.zmax, 201, statsfun)
Amalthea.run(Eω, grid, linop, transform, FT, output_grad_array, status_period=10)

# A two-point `Capillary.gradient` with p0==p1 (density constant in z)
# builds a `ZDepLinopMarcatili` (Phase 7's analytic β1(z) closed form,
# native-eligible), compared here against a genuinely constant-linop
# mode (`make_const_linop`, Phase 1's precomputed-once-in-Julia β1). Both
# native paths are individually correct, and Phase 7's β1 is deliberately
# more accurate than Julia's own adaptive-FD `Modes.dispersion` (see
# docs/dev/native-port/BETA1_ANALYTIC.md) — a tiny, real, per-ω-bin difference
# that accumulates coherently over z and ω, at the ~1e-4 tier
# BETA1_ANALYTIC.md documents. (An earlier version of this test used a
# `< 0.15` tolerance here, based on a measurement that turned out to be
# inflated ~500x by a real bug: `Capillary.jl`'s `dγ0`/`dnwg0` derivatives
# were computed at Julia's *default* BigFloat precision (256 bits), which
# does not always converge for the `neff_wg` Bessel-root closure at small
# core radius — fixed by computing them at a fixed 1024-bit precision
# instead. Do not revert to the wider tolerance; if this fails again,
# suspect a similar precision-convergence issue, not "the known Phase 7
# divergence", and verify with an independent higher-order/higher-precision
# BigFloat derivative before touching the tolerance.)
rel_grad = norm(output_grad.data["Eω"][grid.sidx, :] - output_const.data["Eω"][grid.sidx, :]) /
           norm(output_const.data["Eω"][grid.sidx, :])
rel_grad_array = norm(output_grad_array.data["Eω"][grid.sidx, :] - output_const.data["Eω"][grid.sidx, :]) /
                 norm(output_const.data["Eω"][grid.sidx, :])
@test rel_grad < 1e-3
@test rel_grad_array < 1e-3
end

@testset "envelope" begin
a = 13e-6
gas = :Ar
pres = 5
τ = 30e-15
λ0 = 800e-9
L = 5e-2

# Common setup
grid = Grid.EnvGrid(L, λ0, (160e-9, 3000e-9), 0.5e-12)
inputs = Fields.GaussField(λ0=λ0, τfwhm=τ, energy=1e-6)
responses = (Nonlinear.Kerr_env(PhysData.γ3_gas(gas)),)

# Constant
dens0 = PhysData.density(gas, pres)
dens(z) = dens0
m = Capillary.MarcatiliMode(a, gas, pres, loss=false)
aeff(z) = Modes.Aeff(m, z=z)
_, energyfunω = Fields.energyfuncs(grid);
linop, βfun!, _, _ = LinearOps.make_const_linop(grid, m, λ0);
Eω, transform, FT = Amalthea.setup(grid, dens, responses, inputs, βfun!, aeff)
statsfun = Stats.collect_stats(grid, Eω,
                               Stats.ω0(grid),
                               Stats.energy(grid, energyfunω))
output_const = Output.MemoryOutput(0, grid.zmax, 201, statsfun)
Amalthea.run(Eω, grid, linop, transform, FT, output_const, status_period=10)

# Gradient
coren, densityfun = Capillary.gradient(gas, L, pres, pres)
m = Capillary.MarcatiliMode(a, coren, loss=false)
aeff(z) = Modes.Aeff(m, z=z)
_, energyfunω = Fields.energyfuncs(grid)
linop, βfun! = LinearOps.make_linop(grid, m, λ0)
Eω, transform, FT = Amalthea.setup(
    grid, densityfun, responses, inputs, βfun!, aeff)
statsfun = Stats.collect_stats(grid, Eω,
                               Stats.ω0(grid),
                               Stats.energy(grid, energyfunω))
output_grad = Output.MemoryOutput(0, grid.zmax, 201, statsfun)
Amalthea.run(Eω, grid, linop, transform, FT, output_grad, status_period=10)

# Gradient array
coren, densityfun = Capillary.gradient(gas, [0,L], [pres, pres]);
m = Capillary.MarcatiliMode(a, coren, loss=false)
aeff(z) = Modes.Aeff(m, z=z)
_, energyfunω = Fields.energyfuncs(grid)
linop, βfun! = LinearOps.make_linop(grid, m, λ0)
Eω, transform, FT = Amalthea.setup(
    grid, densityfun, responses, inputs, βfun!, aeff)
statsfun = Stats.collect_stats(grid, Eω,
                               Stats.ω0(grid),
                               Stats.energy(grid, energyfunω))
output_grad_array = Output.MemoryOutput(0, grid.zmax, 201, statsfun)
Amalthea.run(Eω, grid, linop, transform, FT, output_grad_array, status_period=10)

# See the "field" testset's comment above (Phase 7 β1 deliberate divergence,
# now correctly at its documented ~1e-4-and-below tier after fixing the
# BigFloat-precision bug in `Capillary.jl`). Measured envelope-grid
# discrepancy here is ~5e-10 — tighter than the field-grid case since this
# config's bandwidth is narrower.
rel_grad = norm(output_grad.data["Eω"][grid.sidx, :] - output_const.data["Eω"][grid.sidx, :]) /
           norm(output_const.data["Eω"][grid.sidx, :])
rel_grad_array = norm(output_grad_array.data["Eω"][grid.sidx, :] - output_const.data["Eω"][grid.sidx, :]) /
                 norm(output_const.data["Eω"][grid.sidx, :])
@test rel_grad < 1e-7
@test rel_grad_array < 1e-7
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
