using TestItems

@testitem "Full_freespace" tags=[:sim_propagation] begin
import Test: @test, @testset

@testset "Full 3D propagation" begin
using Amalthea
import FFTW
import Amalthea.PhysData: wlfreq
import LinearAlgebra: norm

gas = :Ar
pres = 1

τ = 10e-15
λ0 = 800e-9

w0 = 500e-6
energy = 1e-12
L = 2

R = 4e-3
N = 128

grid = Grid.RealGrid(L, 800e-9, (400e-9, 2000e-9), 80e-15)
xygrid = Grid.FreeGrid(R, N)

x = xygrid.x

dens0 = PhysData.density(gas, pres)
densityfun(z) = dens0

responses = (Nonlinear.Kerr_field(PhysData.γ3_gas(gas)),)

linop = LinearOps.make_const_linop(grid, xygrid, PhysData.ref_index_fun(gas, pres))
normfun = NonlinearRHS.const_norm_free(grid, xygrid, PhysData.ref_index_fun(gas, pres))

inputs = Fields.GaussGaussField(λ0=λ0, τfwhm=τ, energy=energy, w0=w0)

Eω, transform, FT = Amalthea.setup(grid, xygrid, densityfun, normfun, responses, inputs)

output = Output.MemoryOutput(0, grid.zmax, 21)

Amalthea.run(Eω, grid, linop, transform, FT, output, max_dz=Inf, init_dz=1e-1)

Eout = output.data["Eω"] # (ω, ky, kx, z)

ω0idx = argmin(abs.(grid.ω .- wlfreq(λ0)))
λ0 = 2π*PhysData.c/grid.ω[ω0idx]
n = real(PhysData.ref_index(gas, λ0, pres))
w1 = w0 * hypot(1, L*λ0/(n*π*w0^2))
@test w1 > 2w0

Eω0yx = FFTW.ifft(Eout[ω0idx, :, :, end], (1, 2))
Iω0yx = abs2.(Eω0yx)
Iω0y = Maths.normbymax(dropdims(sum(Iω0yx, dims=2), dims=2))
Iω0x = Maths.normbymax(dropdims(sum(Iω0yx, dims=1), dims=1))

@testset "Gaussian cut $axis" for (axis, pos, measured) in
        ((:x, xygrid.x, Iω0x), (:y, xygrid.y, Iω0y))
    expected = exp.(-2 .* (pos ./ w1).^2)
    @test maximum(abs.(measured - expected))/norm(measured) < 5e-5
    @test norm(measured - expected)/norm(expected) < 2e-4
    @test norm(measured - exp.(-2 .* (pos ./ w0).^2)) > 0.1norm(measured)
end
end
end
