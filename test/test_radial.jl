using TestItems

@testitem "Radial" tags=[:sim_propagation] begin
import Test: @test, @testset
import Amalthea
import Amalthea: Grid, PhysData, Nonlinear, Ionisation, NonlinearRHS, Output, LinearOps, Fields
import Hankel
import LinearAlgebra: norm

@testset "Radial propagation" begin
gas = :Ar
pres = 1.2
τ = 20e-15
λ0 = 800e-9
w0 = 40e-6
energy = 1e-12
L = 0.6
# Resolve the 40 μm waist and include the tails at both ends.
R = 5e-3
N = 240

grid = Grid.RealGrid(L, 800e-9, (400e-9, 2000e-9), 0.2e-12)
q = Hankel.QDHT(R, N, dim=2)

dens0 = PhysData.density(gas, pres)
densityfun(z) = dens0
ionpot = PhysData.ionisation_potential(gas)
ionrate = mktempdir() do cachedir
    Ionisation.IonRatePPTCached(gas, λ0; cachedir)
end
responses = (Nonlinear.Kerr_field(PhysData.γ3_gas(gas)),
             Nonlinear.PlasmaCumtrapz(grid.to, grid.to, ionrate, ionpot))
linop = LinearOps.make_const_linop(grid, q, PhysData.ref_index_fun(gas, pres))
normfun = NonlinearRHS.const_norm_radial(grid, q, PhysData.ref_index_fun(gas, pres))

inputs = Fields.GaussGaussField(λ0=λ0, τfwhm=τ, energy=energy, w0=w0, propz=-0.3)

Eω, transform, FT = Amalthea.setup(grid, q, densityfun, normfun, responses, inputs)
output = Output.MemoryOutput(0, grid.zmax, 201)
Amalthea.run(Eω, grid, linop, transform, FT, output)

ω0idx = argmin(abs.(grid.ω .- 2π*PhysData.c/λ0))

Iλ0 = abs2.(q \ output["Eω"][ω0idx:ω0idx, :, :])[1, :, :]
λ0 = 2π*PhysData.c/grid.ω[ω0idx]
@test output["z"] == collect(range(0, L; length=201))
profile(i) = Iλ0[:, i] / maximum(Iλ0[:, i])
# At the symmetric endpoints an unchanged input could pass. Probe a
# well-resolved plane on each side of the waist and both endpoints.
@testset "radial plane $i" for i in (1, 51, 151, 201)
    # The input is back-propagated in vacuum. During the solve, the
    # paraxial diffraction phase scales as z/k in the gas.
    n = real(PhysData.ref_index(gas, λ0, pres))
    z = output["z"][i]/n - L/2
    w = w0 * hypot(1, z*λ0/(π*w0^2))
    analytic = exp.(-2 .* (q.r ./ w).^2)
    expected = analytic / maximum(analytic)
    observed = profile(i)
    peak_error = maximum(abs.(observed - expected))/norm(observed)
    @info "Radial shape error" i peak_error
    @test peak_error < 1.5e-4
    @test norm(observed - expected)/norm(expected) < 1e-3
end
@test norm(profile(51) - profile(1)) / norm(profile(1)) > 0.1
end

end
