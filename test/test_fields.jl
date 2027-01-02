using TestItems

@testitem "Fields" tags=[:fields] begin
import Test: @test, @testset
using Amalthea
import FFTW
import Statistics: mean, std
import Random: MersenneTwister
import Amalthea: Hankel

# note that most of the Fields.jl code is tested in many other modules

function getceo(t, Et, It, ω0)
    Δt = t[argmax(It)] - t[argmax(Et)]
    Δt*ω0
end

function pulse_plan(grid)
    grid isa Grid.RealGrid ? FFTW.plan_rfft(similar(grid.t), 1) :
                             FFTW.plan_fft(similar(grid.t, ComplexF64), 1)
end
analytic_pulse(grid, Et) = grid isa Grid.RealGrid ? Maths.hilbert(Et) : Et
carrier(grid, Et) = grid isa Grid.RealGrid ? Et : real.(Et .* cis.(grid.ω0 .* grid.t))

@testset "Heterogeneous field tuples" begin
    args = (; λ0=800e-9, τfwhm=18e-15, energy=1e-6)
    grid = Grid.RealGrid(0.1, args.λ0, (200e-9, 3000e-9), 250e-15)
    FT = pulse_plan(grid)
    a = Fields.GaussField(; args...)
    b = Fields.SechField(; args...)
    left, right = a(grid, FT), b(grid, FT)
    @test typeof(a) != typeof(b)
    named = ((mode=1, fields=(a,)), (mode=1, fields=(b,)))
    for mixed in ((a, b), named)
        @test Amalthea.doinput_sm(grid, mixed, FT) ≈ left + right
        output = zeros(ComplexF64, length(grid.ω), 2)
        Amalthea.doinput_mm!(output, grid, mixed, FT)
        @test output[:, 1] ≈ left + right
        @test iszero(output[:, 2])
    end
    q = Hankel.QDHT(500e-6, 16, dim=2)
    beams = (Fields.GaussGaussField(; args..., w0=150e-6),
             Fields.GaussGaussField(; args..., w0=150e-6, m=2.0))
    @test typeof(beams[1]) != typeof(beams[2])
    radial = FFTW.plan_rfft(zeros(length(grid.t), length(q.r)), 1; flags=FFTW.ESTIMATE)
    combined = zeros(ComplexF64, length(grid.ω), length(q.r))
    Amalthea.doinputs_fs!(combined, grid, q, radial, beams)
    @test combined ≈ beams[1](grid, q, radial) + beams[2](grid, q, radial)
end

@testset "Pulse properties $GridType" for GridType in (Grid.RealGrid, Grid.EnvGrid)
    λ0, τfwhm, energy = 800e-9, 30e-15, 1e-6
    grid = GridType(1.0, λ0, (160e-9, 3000e-9), 10e-12)
    FT = pulse_plan(grid)
    δt = grid.t[2]-grid.t[1]
    energy_t, energy_ω = Fields.energyfuncs(grid)
    @testset "$pulse" for pulse in (Fields.GaussField, Fields.SechField)
        @testset "Wavelength $λ" for λ in (λ0, 320e-9)
            spectrum = pulse(; λ0=λ, τfwhm, energy, ϕ=[0.0, 0.0])(grid, FT)
            @test PhysData.wlfreq(grid.ω[argmax(abs2.(spectrum))]) ≈ λ rtol=3e-4
        end
        Eω = pulse(; λ0, τfwhm, energy, ϕ=[0.0, 0.0])(grid, FT)
        Et = FT \ Eω
        @test energy_t(Et) ≈ energy rtol=1e-14
        @test energy_ω(Eω) ≈ energy rtol=1e-12
        intensity = abs2.(analytic_pulse(grid, Et))
        tol = GridType === Grid.RealGrid ? 1e-5 : (pulse === Fields.GaussField ? 2e-5 : 3e-5)
        @test Maths.fwhm(grid.t, intensity) ≈ τfwhm rtol=tol
        @testset "Position $delay" for delay in (-5e-15, 0.0, 5e-15)
            shifted = pulse(; λ0, τfwhm, energy, ϕ=[0.0, delay])(grid, FT)
            profile = abs2.(analytic_pulse(grid, FT \ shifted))
            @test abs(grid.t[argmax(profile)] - delay) <= δt/2
            @test abs(Maths.moment(grid.t, profile) - delay) < 1e-5δt
        end
        zero_phase = FT \ pulse(; λ0, τfwhm, energy, ϕ=[0.0])(grid, FT)
        @test getceo(grid.t, carrier(grid, zero_phase),
                     abs2.(analytic_pulse(grid, zero_phase)), PhysData.wlfreq(λ0)) == 0
    end
end

@testset "CEO $GridType" for GridType in (Grid.RealGrid, Grid.EnvGrid)
    λ0, τfwhm, energy = 800e-9, 30e-15, 1e-6
    grid = GridType(1.0, λ0, (100e-9, 3000e-9), 1e-12)
    FT = pulse_plan(grid)
    δt = grid.t[2] - grid.t[1]
    ω0 = PhysData.wlfreq(λ0)
    @testset "$pulse" for pulse in (Fields.GaussField, Fields.SechField)
        reference = pulse(; λ0, τfwhm, energy, ϕ=[0.0])(grid, FT)
        # Use integer sample offsets. The spectral factor exp(-iϕ) delays
        # the carrier maximum relative to the envelope for positive ϕ.
        for i in -1:10
            ϕ = i*δt*ω0
            Eω = pulse(; λ0, τfwhm, energy, ϕ=[ϕ])(grid, FT)
            @test Eω ≈ reference .* cis(-ϕ) rtol=1e-12
            Et = FT \ Eω
            intensity = abs2.(analytic_pulse(grid, Et))
            @test getceo(grid.t, carrier(grid, Et), intensity, ω0) ≈ -ϕ rtol=1e-10
        end
    end
end

@testset "CW fields" begin
    λ0 = 1064e-9
    Pavg = 20.0
    Δλ = 4e-9
    grid = Grid.EnvGrid(1.0, λ0, (980e-9, 1160e-9), 500e-12)
    x = Array{ComplexF64}(undef, length(grid.t))
    FT = FFTW.plan_fft(x, 1)
    input = Fields.CWSech(λ0=λ0, Pavg=Pavg, Δλ=Δλ, rng=MersenneTwister(0))
    Eω = input(grid, FT)
    Et = FT \ Eω
    I = Fields.It(Et, grid)
    istart = findfirst(isequal(1.0), grid.twin)
    iend = findlast(isequal(1.0), grid.twin)
    # test average power
    @test isapprox(mean(I[istart:iend]), Pavg, rtol=5e-16)
    # test coherence time
    @test isapprox(Processing.coherence_time(grid, Et), 3.35/(PhysData.c*(Δλ)/λ0^2*2π), rtol=1e-2)
    idcs = sortperm(PhysData.wlfreq.(grid.ω))
    # test spectral width
    @test isapprox(Maths.fwhm(PhysData.wlfreq.(grid.ω)[idcs], abs2.(Eω[idcs])), Δλ, rtol=3e-3)
    # now do the same for a number of realisations
    Eωs = hcat([Fields.CWSech(λ0=λ0, Pavg=Pavg, Δλ=Δλ, rng=MersenneTwister(i))(grid, FT) for i = 1:5]...)
    Iωs = abs2.(Eωs)
    Iωav = mean(Iωs, dims=2)[:,1]
    # test average spectral width
    @test isapprox(Maths.fwhm(PhysData.wlfreq.(grid.ω)[idcs], Iωav[idcs], minmax=:max), Δλ, rtol=6e-4)
    Ets = FFTW.ifft(Eωs, 1)
    Its = abs2.(Ets)
    power = Its[istart:iend, :]
    @test isapprox(mean(power), Pavg, rtol=5e-16)
    # At each time sample, measure the spread across the five realisations.
    @test mean(std, eachrow(power)) > 10
end
##
@testset "Propagation" begin
    λ0 = 800e-9
    τfwhm = 2.5e-15
    grid = Grid.RealGrid(1, λ0, (400e-9, 1200e-9), 500e-15)
    input = Fields.GaussField(λ0=λ0, τfwhm=τfwhm, energy=1e-6)
    x = Array{Float64}(undef, length(grid.t))
    FT = FFTW.plan_rfft(x, 1)
    Eω = input(grid, FT)
    Eωβ1 = Fields.prop_taylor(Eω, grid, [0, 10e-15], λ0)
    Et = FT \ Eωβ1
    @test isapprox(Maths.moment(grid.t, abs2.(Maths.hilbert(Et))), 10e-15, rtol=1e-6)

    # Test sign of dispersion
    Eωβ2 = Fields.prop_taylor(Eω, grid, [0, 0, 15e-30], λ0) # positive chirp
    Et = FT \ Eωβ2
    gab = Maths.gabor(grid.t, Et, [-10e-15, 10e-15], 3e-15) # spectrogram
    ω0 = Maths.moment(grid.ω, abs2.(gab))
    @test ω0[2] - ω0[1] > 1e-6 * ω0[1] # mean frequency at earlier time should be lower (upchirp)

    # Test pulse stretching for Gaussian pulse
    τfwhm = 30e-15
    τ0 = Tools.τfw_to_τ0(τfwhm, :gauss)
    input = Fields.GaussField(λ0=λ0, τfwhm=τfwhm, energy=1e-6)
    Eω = input(grid, FT)
    Eωβ2 = Fields.prop_taylor(Eω, grid, [0, 0, τ0^2], λ0) # should lead to √2 increase
    Et = FT \ Eωβ2
    τfwβ2 = Maths.fwhm(grid.t, abs2.(Maths.hilbert(Et)); method=:spline)
    τ0β2 = Tools.τfw_to_τ0(τfwβ2, :gauss)
    @test τ0β2 ≈ √2 * τ0

    # Test pulse stretching and sign of the dispersion for modal propagation
    ω0 = PhysData.wlfreq(λ0)
    # Artificial mode with τ0^2 2nd order dispersion over 2 m and α=0.1
    β(ω; z=0) = ω0/PhysData.c + 1/(0.999*PhysData.c)*(ω-ω0) + τ0^2/4*(ω-ω0)^2
    α(ω; z=0) = 0.1
    m = Modes.arbitrary(neff=Modes.neff_from_αβ(α, β))
    Eωm = copy(Eω)
    Fields.prop_mode!(Eωm, grid.ω, m, 2, λ0)
    Et = FT \ Eωm
    τfwm = Maths.fwhm(grid.t, abs2.(Maths.hilbert(Et)); method=:spline)
    τ0m = Tools.τfw_to_τ0(τfwm, :gauss)
    @test τ0m ≈ √2 * τ0
    # Check signs are correct:
    # α = 0.1 should give loss
    _, eω = Fields.energyfuncs(grid)
    @test eω(Eω)*exp(-0.2) ≈ eω(Eωm)
    # β2 > 0 should give positive chirp:
    gab = Maths.gabor(grid.t, Et, [-10e-15, 10e-15], 3e-15)
    ω0 = Maths.moment(grid.ω, abs2.(gab))
    @test ω0[2] - ω0[1] > 1e-6 * ω0[1]


    # Test sign of dispersion for glass
    Eωglass = Fields.prop_material(Eω, grid, :SiO2, 0.5e-3, λ0)
    Et = FT \ Eωglass
    gab = Maths.gabor(grid.t, Et, [-10e-15, 10e-15], 3e-15)
    ω0 = Maths.moment(grid.ω, abs2.(gab))
    @test ω0[2] - ω0[1] > 1e-6 * ω0[1]

    # Test sign of dispersion for chirped mirrors
    for mirror in (:PC70, :ThorlabsUMC)
        Eωmirr = Fields.prop_mirror(Eω, grid, 2, mirror) # one pair
        Et = FT \ Eωmirr
        gab = Maths.gabor(grid.t, Et, [-10e-15, 10e-15], 3e-15)
        ω0 = Maths.moment(grid.ω, abs2.(gab))
        @test ω0[1] - ω0[2] > 1e-6 * ω0[1] # negative chirp, so frequency should go down with time
    end

    # custom chirped mirrors
    gdd = -50e-30 # -50 fs² per mirror exactly
    λGDD = collect(range(600e-9, 1000e-9, 256))
    GDD = ones(size(λGDD)) .* gdd
    λR = collect(range(500e-9, 1200e-9, 256))
    R = Maths.planck_taper.(λR, 500e-9, 520e-9, 1180e-9, 1200e-9)
    transfer = PhysData.process_mirror_data(λR, R, λGDD, GDD, λ0, 600e-9, 1000e-9)
    @testset for reflections in 1:10
        Eωmirr = Fields.prop_mirror(Eω, grid, reflections, λR, R, λGDD, GDD, λ0, 600e-9, 1000e-9)
        @test Eωmirr == Fields.prop_mirror(Eω, grid, reflections, transfer)
        Et = FT \ Eωmirr
        gab = Maths.gabor(grid.t, Et, [-10e-15, 10e-15], 3e-15)
        ω0 = Maths.moment(grid.ω, abs2.(gab))
        @test ω0[1] - ω0[2] > 1e-6 * ω0[1] # negative chirp, so frequency should go down with time
        # check that this can be compressed by exactly removing the mirror chirp
        ϕs, Eωcomp = Fields.optcomp_taylor(Eωmirr, grid, λ0)
        @test isapprox(ϕs[3], -reflections*gdd, rtol=1e-4)
    end

    # Strong chirped mirrors need the narrower spectrum of the longer pulse.
    @testset "mirror $mirror" for (mirror, gdd, τ) in (
            (:PC147, -60e-30, 15e-15), (:PC1611, -150e-30, 15e-15),
            (:PC1821, -120e-30, 15e-15), (:HD120, -200e-30, 50e-15),
            (:HD59, -500e-30, 50e-15))
        λ = 1030e-9
        g = Grid.RealGrid(1, λ, (400e-9, 1500e-9), 2e-12)
        plan = pulse_plan(g)
        field = Fields.GaussField(; λ0=λ, τfwhm=τ, energy=1e-6)(g, plan)
        reflected = Fields.prop_mirror(field, g, 1, mirror)
        gab = Maths.gabor(g.t, plan \ reflected, [-10e-15, 10e-15], 3e-15)
        centres = Maths.moment(g.ω, abs2.(gab))
        @test centres[1] - centres[2] > 1e-6 * centres[1]
        phase, _ = Fields.optcomp_taylor(reflected, g, λ; order=3)
        @test phase[3] ≈ -gdd rtol=0.1
    end

    # check (back-)propagation for all gases with a large grid
    λ0 = 800e-9
    τfwhm = 2.5e-15
    grid = Grid.RealGrid(1, λ0, (70e-9, 4e-6), 500e-15)
    input = Fields.GaussField(λ0=λ0, τfwhm=τfwhm, energy=1e-6)
    x = Array{Float64}(undef, length(grid.t))
    FT = FFTW.plan_rfft(x, 1)
    Eω = input(grid, FT)
    @testset "gas propagation $g" for g in PhysData.gas
        Eωgas = Fields.prop_material(Eω, grid, g, 10, λ0)
        Et = FT \ Eωgas
        gab = Maths.gabor(grid.t, Et, [-10e-15, 10e-15], 3e-15)
        ω0 = Maths.moment(grid.ω, abs2.(gab))
        @test ω0[2] - ω0[1] > 1e-6 * ω0[1]

        Eωgas = Fields.prop_material(Eω, grid, g, -10, λ0)
        Et = FT \ Eωgas
        gab = Maths.gabor(grid.t, Et, [-10e-15, 10e-15], 3e-15)
        ω0 = Maths.moment(grid.ω, abs2.(gab))
        @test ω0[1] - ω0[2] > 1e-6 * ω0[1]
    end

end
##
@testset "Compression $case" for case in (:short, :long, :third_order, :silica)
    long = case === :long
    λ0, τfwhm = long ? (1030e-9, 220e-15) : (800e-9, 10e-15)
    grid = long ? Grid.RealGrid(1, λ0, (980e-9, 1080e-9), 20e-12) :
                  Grid.RealGrid(1, λ0, (400e-9, 1200e-9), 500e-15)
    FT = pulse_plan(grid)
    Eω = Fields.GaussField(; λ0, τfwhm, energy=1e-6)(grid, FT)
    if case === :silica
        chirped = Fields.prop_material(Eω, grid, :SiO2, 2e-3, λ0)
        d, compressed = Fields.optcomp_material(chirped, grid, :SiO2, λ0, -1e-2, 1e-2)
        @test d ≈ -2e-3
    else
        phase = case === :third_order ? [0, 0, 100e-30, 800e-45] :
                [0, 0, long ? 4e-25 : 100e-30]
        chirped = Fields.prop_taylor(Eω, grid, phase, λ0)
        kwargs = case === :third_order ? (; order=3) : (;)
        correction, compressed = Fields.optcomp_taylor(chirped, grid, λ0; kwargs...)
        @test all(correction .≈ -phase)
    end
    duration(spectrum) = Maths.fwhm(grid.t, abs2.(Maths.hilbert(FT \ spectrum)))
    @test duration(chirped) > 1.1τfwhm
    @test duration(compressed) ≈ τfwhm rtol=1e-3
end

@testset "Gaussian beam initialisation" begin
    a = 16e-6
    gas = :Kr
    pres = 17.2
    τfwhm = 230e-15
    λ0 = 1030e-9
    energy = 5.2e-6
    modes = (
        Capillary.MarcatiliMode(a, gas, pres, n=1, m=1, kind=:HE, ϕ=0.0, loss=false),
        Capillary.MarcatiliMode(a, gas, pres, n=1, m=2, kind=:HE, ϕ=0.0, loss=false),
        Capillary.MarcatiliMode(a, gas, pres, n=1, m=3, kind=:HE, ϕ=0.0, loss=false),
        Capillary.MarcatiliMode(a, gas, pres, n=1, m=4, kind=:HE, ϕ=0.0, loss=false),
        Capillary.MarcatiliMode(a, gas, pres, n=2, m=1, kind=:HE, ϕ=0.0, loss=false),
        Capillary.MarcatiliMode(a, gas, pres, n=3, m=1, kind=:HE, ϕ=0.0, loss=false),
        Capillary.MarcatiliMode(a, gas, pres, n=0, m=1, kind=:TE, ϕ=0.0, loss=false),
        Capillary.MarcatiliMode(a, gas, pres, n=0, m=1, kind=:TM, ϕ=0.0, loss=false)
    )
    inputs = Fields.gauss_beam_init(modes, 2π/λ0, a*0.64, Fields.GaussField, λ0=λ0, τfwhm=τfwhm, energy=energy)
    @test [input.mode for input in inputs] == collect(eachindex(modes))
    @test inputs[1].fields[1].energy/energy ≈ 0.9807131210817726
    @test inputs[2].fields[1].energy/energy ≈ 0.006182621678046407
    @test inputs[3].fields[1].energy/energy ≈ 0.0013567813790567626
    @test inputs[4].fields[1].energy/energy ≈ 0.0008447236094573648
    @test inputs[5].fields[1].energy/energy < 1e-20
    @test inputs[6].fields[1].energy/energy < 2e-20
    @test inputs[7].fields[1].energy/energy < 1e-20
    @test inputs[8].fields[1].energy/energy < 1e-20

    # Now test that overlap integrals also work for diverging beams and produce
    # sensible results
    a = 100e-6
    w0 = 0.64a
    λ = 800e-9
    k = 2π/λ
    zr = π*w0^2/λ

    mode = Capillary.MarcatiliMode(a)
    beam = Fields.normalised_gauss_beam(k, w0)
    @test abs2.(Modes.overlap(mode, beam)) ≈ 0.9807131210817726
    # test diverged beams
    beam2 = Fields.normalised_gauss_beam(k, w0; z=zr)
    @test abs2.(Modes.overlap(mode, beam2)) < abs2.(Modes.overlap(mode, beam))
    beam2 = Fields.normalised_gauss_beam(k, w0; z=-zr)
    @test abs2.(Modes.overlap(mode, beam2)) < abs2.(Modes.overlap(mode, beam))
end

@testset "DataField" begin
    # create a Gaussian pulse with a delay in the frequency domain, write it to a file,
    # load it back in a check it produces the correct pulse
    import DelimitedFiles: writedlm, readdlm
    import FFTW
    λlims = (200e-9, 4e-6)
    trange = 200e-15
    τfwhm = 10e-15
    τ0 = 20e-15
    λ0 = 800e-9
    f0 = PhysData.c/λ0
    σt = Maths.fwhm_to_σ(τfwhm)
    σf = 1/(4π*σt)
    f = collect(range(PhysData.c/λlims[2], PhysData.c/λlims[1]; length=2048))
    If = Maths.gauss.(f, σf; x0=f0)
    ϕ = @. -2π*τ0*(f-f0) # Fourier transform in the maths convention here--pos. delay = neg. slope
    dat = [f If ϕ]
    grid = Grid.RealGrid(1, λ0, λlims, trange)
    FT = FFTW.plan_rfft(copy(grid.t), 1)
    field = mktempdir() do td
        tf = joinpath(td, "field.dat")
        writedlm(tf, dat, ' ')

        @test readdlm(tf, ' ') == dat

        Fields.DataField(tf; energy=1e-6)
    end
    Eω = field(grid, FT)
    t, Et = Processing.getEt(grid, Eω)
    @test isapprox(Maths.fwhm(t, abs2.(Et)), τfwhm, rtol=1e-5)
    @test isapprox(Maths.moment(t, abs2.(Et)), τ0, rtol=1e-5)
end

@testset "CEP optimisation" begin
    τfwhm = 3e-15
    λ0 = 800e-9
    energy = 1e-6
    grid = Grid.RealGrid(1.0, λ0, (100e-9, 3000e-9), 500e-15)
    δt = grid.t[2] - grid.t[1]
    ϕCEO = δt*PhysData.wlfreq(λ0)
    x = Array{Float64}(undef, length(grid.t))
    FT = FFTW.plan_rfft(x, 1)

    input = Fields.GaussField(λ0=λ0, τfwhm=τfwhm, energy=energy, ϕ=[ϕCEO])
    Eω = input(grid, FT)
    ϕopt, Eωopt = Fields.optfield_cep(Eω, grid)
    Et = FT \ Eωopt
    It = abs2.(Maths.hilbert(Et))
    # check that the optimisation has found the correct value
    @test isapprox(ϕopt, ϕCEO, rtol=1e-6)
    @test isapprox(getceo(grid.t, Et, It, PhysData.wlfreq(λ0)), 0.0, rtol=1e-15, atol=1e-15)

    Eωm = [Eω zero(Eω)]
    ϕoptm, Eωopt = Fields.optfield_cep(Eωm, grid)
    @test size(Eωopt) == size(Eωm)
    @test ϕoptm == ϕopt
    @test all(iszero, Eωopt[:, 2])
    nCEO = 4
    Eωmm = zeros(ComplexF64, (length(grid.ω), 2, nCEO))
    for ii in 1:nCEO
        ϕCEO = δt*PhysData.wlfreq(λ0)*ii
        input = Fields.GaussField(λ0=λ0, τfwhm=τfwhm, energy=energy, ϕ=[ϕCEO])
        Eω = input(grid, FT)
        Eωmm[:, 1, ii] .= Eω
    end
    ϕoptmm, Eωoptmm = Fields.optfield_cep(Eωmm, grid)
    @test size(Eωoptmm) == size(Eωmm)
    for ii in 1:nCEO
        ϕCEO = δt*PhysData.wlfreq(λ0)*ii
        @test isapprox(ϕoptmm[ii], ϕCEO, rtol=1e-6)
        @test Eωoptmm[:, 1, ii] ≈ Eωmm[:, 1, ii] .* cis(ϕoptmm[ii]) rtol=1e-13
        @test all(iszero, Eωoptmm[:, 2, ii])
    end
end

@testset "free-space inputs: radial" begin
    λ0 = 800e-9
    τfwhm = 10e-15
    energy = 1e-6

    w0 = 100e-6
    propz = 1.0

    zr = π*w0^2/λ0
    w1 = w0*sqrt(1 + (propz/zr)^2)

    R = 4w1
    N = 1024

    grid = Grid.EnvGrid(1, λ0, (400e-9, 6e-6), 100e-15)

    q = Hankel.QDHT(R, N, dim=2)

    xt = zeros(Float64, length(grid.t), length(q.r))
    FT = FFTW.plan_fft(xt, 1, flags=FFTW.ESTIMATE)

    Eωk = Fields.GaussGaussField(;λ0, τfwhm, energy, w0, propz)(grid, q, FT)

    r = Hankel.Rsymmetric(q)
    Eωr = Hankel.symmetric(q \ Eωk, q)

    Iωr = abs2.(Eωr)
    Ir = dropdims(sum(Iωr; dims=1); dims=1)
    w1q = 2Maths.rms_width(r, Ir)

    @test isapprox(w1q, w1; rtol=1e-3)
end

@testset "free-space inputs: full 3D" begin
    λ0 = 800e-9
    τfwhm = 10e-15
    energy = 1e-6

    w0 = 100e-6
    propz = 1.0

    zr = π*w0^2/λ0
    w1 = w0*sqrt(1 + (propz/zr)^2)

    R = 2w1
    N = 256
    grid = Grid.EnvGrid(1, λ0, (400e-9, 6e-6), 100e-15)
    xygrid = Grid.FreeGrid(R, N)

    xr = Array{ComplexF64}(undef, length(grid.t), length(xygrid.y), length(xygrid.x))
    FT = FFTW.plan_fft(xr, (1, 2, 3), flags=FFTW.ESTIMATE)

    Eωk = Fields.GaussGaussField(;λ0, τfwhm, energy, w0, propz)(grid, xygrid, FT)

    Etxy = FT \ Eωk

    Ixy = dropdims(sum(abs2.(Etxy); dims=1); dims=1)

    Ix = dropdims(sum(Ixy; dims=1); dims=1)
    Iy = dropdims(sum(Ixy; dims=2); dims=2)

    w1x = 2Maths.rms_width(xygrid.x, Ix)
    w1y = 2Maths.rms_width(xygrid.y, Iy)

    @test isapprox(w1x, w1; rtol=1e-2)
    @test isapprox(w1y, w1; rtol=1e-2)
end

end
