using TestItems

@testitem "Modes" tags=[:physics] begin
import Test: @test, @testset, @test_throws
import FunctionZeros: besselj_zero
import SpecialFunctions: besselj
import LinearAlgebra: norm
import FFTW
using Amalthea
import Amalthea: Hankel
import Amalthea.PhysData: wlfreq


@testset "delegation" begin
    cm = Capillary.MarcatiliMode(75e-6, :HeB, 5.9)
    m = Modes.delegated(cm)
    @test Modes.Aeff(m) ≈ 8.42157534886545e-09
    @test abs(1e9*Modes.zdw(m) - 562) < 1
    n(m, ω; z=0) = real(Modes.neff(m, ω; z=z))
    m2 = Modes.delegated(Capillary.MarcatiliMode(75e-6, :HeB, 1.0), neff=n)
    @test Modes.α(m2, 2e15) == 0
    @test Modes.α(m2, wlfreq(800e-9)) == 0

    dm = Modes.delegated(cm, Aeff=(m; z=0) -> 0.5)
    @test Modes.Aeff(dm) == 0.5
    @test Modes.N(dm) == Modes.N(m)
    @test Modes.β(dm, 2e15) == Modes.β(m, 2e15)

    # fully delegated test
    n(ω; z=0) = 1.0 + 3.0im
    m3 = Modes.arbitrary(neff=n,
                         dimlimits=(;z=0)->(:polar, (0.0, 0.0), (100e-6, 2π)),
                         Aeff=(;z=0) -> 1e-5,
                         N=(;z=0) -> 1)
    @test Modes.α(m3, 1.5e15) == 2*3*1.5e15/PhysData.c
    @test Modes.β(m3, 1.5e15) == 1.5e15/PhysData.c
    @test Modes.Aeff(m3) == 1e-5
    @test Modes.N(m3) == 1
    @test_throws "not defined for this mode" Modes.field(m3, (0.0, 0.0))

    m4 = Modes.arbitrary(neff=Modes.neff_from_αβ((ω; z=0) -> 6*ω/PhysData.c,
                                                 (ω; z=0) -> ω/PhysData.c))
    @test Modes.α(m4, 1.5e15) ≈ 2*3*1.5e15/PhysData.c
    @test Modes.β(m4, 1.5e15) ≈ 1.5e15/PhysData.c
    @test Modes.neff(m4, 1.5e15) ≈ 1.0 + 3.0im
end

# Two distinct Bessel modes on an aperture twice the capillary radius.
# Construct the temporal shape independently of Fields.GaussField.
function incident(grid, a, q, index, λ, duration, delay, peak)
    radial = besselj.(0, besselj_zero(0, index) .* q.r ./ a)
    radial[q.r .> a] .= 0
    power = @. peak * exp(-4log(2)*((grid.t-delay)/duration)^2)
    field = @. sqrt(power)*cos(2π*PhysData.c/λ*grid.t)
    return field .* radial', FFTW.rfft(field)
end

@testset "overlap" begin
a = 100e-6
m = Capillary.MarcatiliMode(a, :HeB, 1.0, model=:reduced)
r = collect(range(0, a, length=2^16))
unm = besselj_zero(0, 1)
Er = besselj.(0, unm*r/a) # spatial profile of the HE11 mode - overlap should be perfect
η = Modes.overlap(m, r, Er; dim=1)
@test abs2(η[1]) ≈ 1
unm = besselj_zero(0, 2)
Er = besselj.(0, unm*r/a) # spatial profile of HE12 - overlap should be 0
η = Modes.overlap(m, r, Er; dim=1)
@test isapprox(abs2(η[1]), 0, atol=1e-18)
# Check that we reproduce the optimal coupling for Gaussian beams at w₀ = 0.64a
fac = collect(range(0.3, stop=0.9, length=128))
ηn = zero(fac)
r = collect(range(0, 4a, length=2^16))
m = Capillary.MarcatiliMode(a, :HeB, 1.0, model=:reduced, m=1)
for i in eachindex(fac)
    w0 = fac[i]*a
    Er = Maths.gauss.(r, w0/sqrt(2))
    ηn[i] = abs2.(Modes.overlap(m, r, Er, dim=1)[1])
end
@test 0.63 < fac[argmax(ηn)] < 0.65
@test 0.97 < maximum(ηn) < 1

#= Testing that the sum of all modes is 1, i.e. the normalised overlap preserves the
    total energy =#
fac = 0.45
w0 = fac*a
Er = Maths.gauss.(r, w0/sqrt(2))
s = 0
for mi = 1:10
    m = Capillary.MarcatiliMode(a, :HeB, 1.0, model=:reduced, m=mi)
    η = Modes.overlap(m, r, Er, dim=1)[1]
    s += abs2(η)
end
@test isapprox(s, 1, rtol=1e-4)

#= Testing non-normalised overlap integrals. First we create a spatial field that consists
    of two pulses: one 30 fs pulse at 800 nm with the spatial shape of the HE11 mode,
    and one 15 fs pulse at 400 nm with the spatial shape of the HE12 mode.
    We then calculate the non-normalised overlap integral of this spatial field with
    the HE11 and HE12 modes of a capillary and check that we reproduce the pulses that we
    put in at the beginning, as well as their energy. =#
a = 100e-6 # capillary radius
# spatial grid, with a bigger aperture than the capillary - as we would have in a simulation
q = Hankel.QDHT(2a, 512)
grid = Grid.RealGrid(1, 800e-9, (200e-9, 2000e-9), 0.5e-12)
Etr1, Eω1 = incident(grid, a, q, 1, 800e-9, 30e-15, 0., 1.)
Etr2, Eω2 = incident(grid, a, q, 2, 400e-9, 15e-15, 0., 4.)

# The total spatio-temporal field is the sum of the two pulses
Etr = Etr1 .+ Etr2
Eωr = FFTW.rfft(Etr, 1)

ert, _ = Fields.energyfuncs(grid, q)
energy1 = ert(Etr1)
energy2 = ert(Etr2)
@test ert(Etr) ≈ energy1 + energy2

m1 = Capillary.MarcatiliMode(a, :HeB, 1.0, model=:reduced, m=1)
m2 = Capillary.MarcatiliMode(a, :HeB, 1.0, model=:reduced, m=2)
Eωm1 = Modes.overlap(m1, q.r, Eωr; dim=2, norm=false)
Eωm2 = Modes.overlap(m2, q.r, Eωr; dim=2, norm=false)

et, _ = Fields.energyfuncs(grid)
@testset "recovered pulse $idx" for (idx, spectrum, projected, energy) in
        ((1, Eω1, Eωm1, energy1), (2, Eω2, Eωm2, energy2))
    @test size(projected) == (length(spectrum), 1)
    Et = FFTW.irfft(projected[:, 1], length(grid.t))
    @test et(Et) ≈ energy rtol=1e-3
    recovered = vec(projected)/norm(projected)
    @test maximum(abs, recovered - spectrum/norm(spectrum)) < 1e-3maximum(abs, recovered)
end
end

@testset "overlap with interpolation" begin
#= Here we test the complete decomposition of a field into two modes while also re-gridding
    onto a new time grid. We create two pulses in different spatial modes with different
    arrival times and durations on one grid and check that we reproduce them on a new grid.
    =#
a = 100e-6 # capillary radius
# spatial grid, with a bigger aperture than the capillary - as we would have in a simulation
q = Hankel.QDHT(2a, 512)
grid = Grid.RealGrid(1, 800e-9, (400e-9, 1000e-9), 0.5e-12)

fwhm1 = 30e-15
τ1 = -5e-15
fwhm2 = 15e-15
τ2 = 10e-15

Etr1, _ = incident(grid, a, q, 1, 800e-9, fwhm1, τ1, 1.)
Etr2, _ = incident(grid, a, q, 2, 800e-9, fwhm2, τ2, 4.)

# The total spatio-temporal field is the sum of the two pulses
Etr = Etr1 .+ Etr2
Eωr = FFTW.rfft(Etr, 1)

ert, _ = Fields.energyfuncs(grid, q)
energy1 = ert(Etr1)
energy2 = ert(Etr2)
@test ert(Etr) ≈ energy1 + energy2

modes = (Capillary.MarcatiliMode(a, :HeB, 1.0, model=:reduced, m=1),
         Capillary.MarcatiliMode(a, :HeB, 1.0, model=:reduced, m=2))
newgrid = Grid.RealGrid(1, 800e-9, (160e-9, 3000e-9), 1e-12)

Eωm = Modes.overlap(modes, newgrid, grid, q.r, Eωr)

_, eω = Fields.energyfuncs(newgrid)
@test size(Eωm) == (length(newgrid.ω), 2)
Etm = FFTW.irfft(Eωm, length(newgrid.t), 1)
Itm = abs2.(Maths.hilbert(Etm))
@testset "regridded pulse $idx" for (idx, energy, width, delay) in
        ((1, energy1, fwhm1, τ1), (2, energy2, fwhm2, τ2))
    @test eω(Eωm[:, idx]) ≈ energy rtol=1e-3
    profile = Itm[:, idx]
    @test Maths.fwhm(newgrid.t, profile) ≈ width rtol=1e-4
    @test abs(newgrid.t[argmax(profile)] - delay) < newgrid.t[2]-newgrid.t[1]
    @test Maths.moment(newgrid.t, profile) ≈ delay rtol=1e-3
    expected = @. exp(-4log(2)*((newgrid.t-delay)/width)^2)
    @test maximum(abs, profile/norm(profile) - expected/norm(expected)) < 1e-3maximum(expected)/norm(expected)
end
end

@testset "Orthogonality" begin
a = 100e-6
m1 = Capillary.MarcatiliMode(a; n=1, m=1)
m2 = Capillary.MarcatiliMode(a; n=1, m=2)
@test Modes.overlap(m1, m1) ≈ 1
@test isapprox(Modes.overlap(m1, m2), 0; atol=1e-10)
@test Modes.orthonormal((m1, m2))
# Capillary HE modes are all orthonormal
mm = [Capillary.MarcatiliMode(a; n=1, m=mi) for mi=1:5]
@test Modes.orthonormal(mm)
# Two identical modes in the list - not a valid basis set
@test !Modes.orthonormal([mm..., m1])

m1 = Capillary.MarcatiliMode(a)
m2 = Capillary.MarcatiliMode(a; ϕ=π/2)
@test isapprox(Modes.overlap(m1, m2), 0; atol=1e-10)

m2 = Capillary.MarcatiliMode(2a; ϕ=π/2)
@test_throws "Integration limits for both modes must be the same" Modes.overlap(m1, m2)
end

@testset "makemodes" begin
    a, gas, pressure = 100e-6, :Ar, 1.5
    fixed = (Capillary.MarcatiliMode(a, gas, pressure),
             Capillary.MarcatiliMode(a, :He, 2.0; m=2, loss=false))
    taper = Capillary.MarcatiliMode(z -> a*(1-z), gas, pressure)
    @test typeof(first(fixed)) != typeof(last(fixed))
    @test fixed isa Modes.ModeCollection
    @test fixed isa Capillary.FixedCoreCollection
    @test (fixed..., taper) isa Modes.ModeCollection
    @test !((fixed..., taper) isa Capillary.FixedCoreCollection)
    function check_modes(output, expected; with_gas=true)
        recovered = with_gas ? Processing.makemodes(output) :
                    (@test_logs (:warn, r"Gas fill not available") Processing.makemodes(output))
        grid = Processing.makegrid(output)
        ω = grid.ω[grid.sidx]
        @test length(recovered) == length(expected) == size(output["Eω"], 2)
        for i in eachindex(expected)
            m, ma = recovered[i], expected[i]
            @test (m.a, m.kind, m.n, m.m, m.ϕ, m.loss, m.model) ==
                  (ma.a, ma.kind, ma.n, ma.m, ma.ϕ, ma.loss, ma.model)
            @test Modes.field(m, (0, 0)) == Modes.field(ma, (0, 0))
            @test Modes.field(m, (0.37a, π/7)) == Modes.field(ma, (0.37a, π/7))
            @test m.cladn.(ω; z=0) == ma.cladn.(ω; z=0)
            @test Modes.Aeff(m) == Modes.Aeff(ma)
            @test Modes.N(m) == Modes.N(ma)
            if with_gas
                @test m.coren.(ω; z=0) == ma.coren.(ω; z=0)
                @test Modes.neff.(m, ω) == Modes.neff.(ma, ω)
            else
                @test all(==(1), m.coren.(ω; z=0))
            end
        end
    end
    simulate(modes; polarisation=:linear) = prop_capillary(a, 1, gas, pressure;
        λ0=800e-9, τfwhm=10e-15, energy=1e-9, modes, polarisation,
        λlims=(400e-9, 4e-6), trange=500e-15, plasma=false, kerr=false, shotnoise=false)
    @testset "$n HE modes" for n in 1:8
        expected = [Capillary.MarcatiliMode(a, gas, pressure; m) for m in 1:n]
        check_modes(simulate(n), expected)
    end
    @testset "non-HE modes" begin
        expected = [Capillary.MarcatiliMode(a, gas, pressure; kind=:TM, n=0, m) for m in 1:4]
        check_modes(simulate((:TM01, :TM02, :TM03, :TM04)), expected)
    end
    @testset "circular polarisation" begin
        expected = [Capillary.MarcatiliMode(a, gas, pressure; m, ϕ) for m in 1:4 for ϕ in (0., π/2)]
        check_modes(simulate(4; polarisation=:circular), expected)
    end
    @testset "low-level interface" begin
        λ0 = 800e-9
        grid = Grid.RealGrid(5e-2, λ0, (160e-9, 3000e-9), 1e-12)
        modes = ntuple(m -> Capillary.MarcatiliMode(a, gas, pressure; m, loss=false), 4)
        @test Modes.orthonormal(modes)
        density = PhysData.density(gas, pressure)
        responses = (Nonlinear.Kerr_field(PhysData.γ3_gas(gas)),)
        inputs = Fields.GaussField(; λ0, τfwhm=30e-15, energy=1e-6)
        Eω, transform, FT = Amalthea.setup(grid, z -> density, responses, inputs, modes, :y; full=false)
        linop = LinearOps.make_const_linop(grid, modes, λ0)
        stats = Stats.default(grid, Eω, modes, linop, transform)
        output = Output.MemoryOutput(0, grid.zmax, 201, stats)
        Amalthea.run(Eω, grid, linop, transform, FT, output; status_period=10)
        check_modes(output, modes; with_gas=false)
        filled = Processing.makemodes(output, gas, pressure)
        gradient = Processing.makemodes(output, gas, (pressure, 2pressure), grid.zmax)
        @test_throws "fibre length" Processing.makemodes(output, gas, (pressure, 2pressure))
        @test length(filled) == length(gradient) == length(modes)
        ω = wlfreq(λ0)
        for i in eachindex(modes)
            final = Capillary.MarcatiliMode(a, gas, 2pressure; m=i, loss=false)
            @test Modes.neff(filled[i], ω) == Modes.neff(modes[i], ω)
            @test Modes.neff(gradient[i], ω; z=0.0) ≈ Modes.neff(modes[i], ω) rtol=1e-12
            @test Modes.neff(gradient[i], ω; z=grid.zmax) ≈ Modes.neff(final, ω) rtol=1e-12
            @test !isapprox(Modes.neff(final, ω), Modes.neff(filled[i], ω); rtol=1e-5)
        end
    end
end

@testset "spatial field and fluence" begin
    a = 100e-6
    flength = 0.1
    gas = :He
    pressure = 1
    λ0 = 800e-9
    τfwhm = 30e-15
    energy = 100e-6

    trange = 500e-15
    λlims = (500e-9, 1500e-9)

    @testset "fluence HE1$m" for m = 1:6
        pulse = Pulses.GaussPulse(;λ0, τfwhm, energy, mode=Symbol("HE1$m"))
        out = prop_capillary(a, flength, gas, pressure;
                             λ0, pulses=pulse, λlims, trange, plasma=false, kerr=false, loss=false, shotnoise=false, modes=6)
        x = collect(range(-a, a, 513))
        y = [0.0]
        fluence = Processing.beam(out, x, y, flength)

        # Calculate fluence by normalising Bessel mode to the correct energy
        unm = besselj_zero(0, m)
        mode(r) = besselj(0, unm/a*r)^2
        N = π * a^2 * besselj(1, unm)^2
        # mode(0) = 1.0, so peak fluence is just energy/N
        @test isapprox(fluence[1, length(x)÷2+1], energy/N, rtol=1e-6)
        @test isapprox(energy/N .* mode.(x), fluence[1, :], rtol=1e-6)
    end

    out = prop_capillary(a, flength, gas, pressure;
                         λ0, τfwhm, energy, λlims, trange, plasma=false, kerr=false, loss=false, shotnoise=false, modes=4)

    x = [0.0] # calculate fluence at x = y = 0
    y = copy(x)
    beam = Processing.beam(out, x, y, flength)

    # Calculate fluence by normalising Bessel mode to the correct energy
    u11 = besselj_zero(0, 1)
    N = π * a^2 * besselj(1, u11)^2
    # mode(0) = 1.0, so peak fluence is just energy/N
    @test isapprox(beam[1], energy/N, rtol=1e-6)

    grid = Processing.makegrid(out)
    t, Et0 = Processing.getEtxy(out, (0, 0), flength; oversampling=1) # electric field (V/m)
    et, _ = Fields.energyfuncs(grid)
    # integrate intensity over time -> fluence, compare to peak fluence
    @test isapprox(PhysData.ε_0*PhysData.c/2 * et(real(Et0[:, 1])), energy/N, rtol=1e-6)

    _, Eto = Processing.getEtxy(out, (0, 0), flength; oversampling=8)
    intensity = PhysData.ε_0*PhysData.c/2 * abs2.(Eto[:, 1])
    @test isapprox(maximum(intensity), energy/N/(τfwhm*sqrt(π/(4log(2)))); rtol=1e-5) # check peak intensity

    # check that Etxy gives the same results when called with vectors and single points
    xs = (collect(range(0, a, 16)), collect(range(0, 2π, 8)))
    _, Etxy_grid = Processing.getEtxy(out, xs, flength; oversampling=1)
    @test size(Etxy_grid) == (length(t), 16, 8, 1)
    @test all(iszero, Etxy_grid[:, end, :, :])
    @test maximum(abs, Etxy_grid) > 0
    @testset "comparing at $x1, $x2" for (x1idx, x1) in enumerate(xs[1]), (x2idx, x2) in enumerate(xs[2])
        _, Etthis = Processing.getEtxy(out, (x1, x2), flength; oversampling=1)
        @test Etthis ≈ Etxy_grid[:, x1idx, x2idx, :]
    end
end # testset "spatial field and fluence"

end
