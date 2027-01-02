using TestItems

@testitem "Maths" tags=[:physics] begin
import Test: @test, @testset, @test_throws
import Amalthea: Maths, Grid, Fields
import Amalthea.Modes: hquadrature
import Random: MersenneTwister, shuffle
import FFTW

@testset "Spline query history" begin
    knots = [0., .1, .4, .9, 1.7, 2.2, 3.]
    histories = ([1.5, .2, .2, .1, .9, .4, 2.9, -.1, 3.1],
                 [1.5, .9, .9, .4, .1, 0., 3.])
    for history in histories
        finder = Maths.FastFinder(knots)
        expected = [clamp(searchsortedlast(knots, q)+1, 2, length(knots)) for q in history]
        @test finder.(history) == expected
        spline = Maths.BSpline(knots, sin.(knots))
        # The independent Dierckx evaluator has no FastFinder history.
        @test isapprox(spline.(history), spline.rspl.(history), rtol=1e-13)
    end
    # A failed dispersion search can query NaN before the next valid
    # wavelength. Cover both a fresh lookup and a populated cache.
    finder = Maths.FastFinder(knots)
    for q in (NaN, .1, NaN, .11, prevfloat(BigFloat(knots[4])), knots[4])
        @test finder(q) == clamp(searchsortedlast(knots, q) + 1, 2, length(knots))
    end
    # Capillary construction probes the cladding at 2.5e15 before the first query.
    import Amalthea: Capillary, PhysData
    mode = Capillary.MarcatiliMode(80e-6, :He, 2.1)
    ω = PhysData.wlfreq(300e-9)
    @test isapprox(mode.cladn(ω; z=0), PhysData.ref_index(:SiO2, 300e-9), rtol=1e-13)
    @test isnan(mode.cladn(NaN; z=0))
    @test mode.cladn(PhysData.wlfreq(800e-9); z=0) ≈ PhysData.ref_index(:SiO2, 800e-9) rtol=1e-13
end

@testset "Derivatives" begin
    f(x) = @. 4x^3 + 3x^2 + 2x + 1

    @test isapprox(Maths.derivative(f, 1, 1), 12+6+2)
    @test isapprox(Maths.derivative(f, 1, 2), 24+6)
    @test isapprox(Maths.derivative(f, 1, 3), 24)

    e(x) = @. exp(x)

    x = [1, 2, 3, 4, 5]
    @test isapprox(Maths.derivative(e, 1, 5), exp(1), rtol=1e-6)
    @test isapprox(Maths.derivative.(e, x, 5), exp.(x), rtol=1e-6)

    @test isapprox(Maths.derivative(x -> exp.(2x), 1, 1), 2*exp(2))
    @test isapprox(Maths.derivative(x -> exp.(2x), 1, 2), 4*exp(2))
    @test isapprox(Maths.derivative(x -> exp.(-x.^2), 0, 1), 0, atol=1e-14)

end

@testset "level_xings error paths" begin
    x = collect(range(-1, stop=1, length=100))
    y = Maths.gauss.(x, fwhm=0.2)

    @test_throws "minmax has to be :min or :max" Maths.level_xings(x, y; minmax=:invalid)
    @test_throws "Unknown FWHM method invalid" Maths.level_xings(x, y; method=:invalid)
end

@testset "Moments" begin
    x = collect(range(-10, stop=10, length=513))
    y = Maths.gauss.(x, 1, x0=1)
    @test Maths.moment(x, y) ≈ 1
    @test Maths.moment(x, y, 2) ≈ 2
    @test Maths.rms_width(x, y) ≈ 1

    x0 = [-2.5, -1.0, 0.0, 1.0, 2.5]
    σ = [0.1, 0.5, 1.0, 1.5, 1.5]
    y = zeros(length(x), length(x0))
    for ii = 1:length(x0)
        y[:, ii] = Maths.gauss.(x, σ[ii], x0=x0[ii])
    end
    @test_throws DomainError Maths.moment(x, y, dim=2)
    @test all(isapprox.(transpose(Maths.moment(x, y, dim=1)), x0, atol=1e-5))
    @test all(isapprox.(transpose(Maths.rms_width(x, y, dim=1)), σ, atol=1e-5))

    yt = transpose(y)
    @test_throws DomainError Maths.moment(x, yt, dim=1)
    xm = Maths.moment(x, yt, dim=2)
    @test all(isapprox.(xm, x0, atol=1e-5))
end

@testset "Fourier" begin
    t = collect(range(-10, stop=10, length=513))
    Et = Maths.gauss.(t, fwhm=4).*cos.(4*t)
    EtA = Maths.hilbert(Et)
    @test maximum(abs.(EtA)) ≈ 1
    @test all(isapprox.(real(EtA), Et, atol=1e-9))

    hilbert! = Maths.plan_hilbert!(Et)
    out = complex(Et)
    hilbert!(out, Et)
    @test all(out .≈ EtA)

    hilbert = Maths.plan_hilbert(Et)
    out = hilbert(Et)
    @test all(out .≈ EtA)

    # DC and (for even lengths) Nyquist are neither doubled nor discarded.
    @test Maths.hilbert(fill(2.0, 8)) ≈ fill(2.0, 8)
    Et_nyquist = (-1.0).^(0:7)
    EtA_nyquist = Maths.hilbert(Et_nyquist)
    @test real(EtA_nyquist) ≈ Et_nyquist
    @test imag(EtA_nyquist) ≈ zeros(8) atol=1e-14
    hilbert_nyquist = Maths.plan_hilbert(Et_nyquist)
    @test hilbert_nyquist(Et_nyquist) ≈ EtA_nyquist

    n_odd = 9
    k_high = (n_odd - 1) ÷ 2
    phase = 2π .* k_high .* (0:n_odd-1) ./ n_odd
    Et_high = cos.(phase)
    EtA_high = exp.(1im .* phase)
    @test Maths.hilbert(Et_high) ≈ EtA_high atol=1e-13
    hilbert_high = Maths.plan_hilbert(Et_high)
    @test hilbert_high(Et_high) ≈ EtA_high atol=1e-13

    t = collect(range(-10, stop=10, length=512))
    Et = Maths.gauss.(t, fwhm=4).*cos.(4*t)
    to, Eto = Maths.oversample(t, Et, factor=4)
    @test 4*size(Et)[1] == size(Eto)[1]
    @test all(isapprox.(Eto[1:4:end], Et, rtol=1e-6))

    Etc = Maths.gauss.(t, fwhm=4).*exp.(1im*4*t)
    to, Etco = Maths.oversample(t, Etc, factor=4)
    @test 4*size(Etc)[1] == size(Etco)[1]
    @test all(isapprox.(Etco[1:4:end], Etc, rtol=1e-6))

    t_nyquist = collect(0.0:7.0)
    to, Eto_nyquist = Maths.oversample(t_nyquist, Et_nyquist, factor=4)
    @test to ≈ 0:0.25:7.75
    @test Eto_nyquist ≈ cospi.(to) atol=1e-14
    @test Eto_nyquist[1:4:end] ≈ Et_nyquist atol=1e-14
end

@testset "integration" begin
    x = collect(range(0, stop=8π, length=2^14)).*1e-15
    y = cos.(x.*1e15)
    yi = sin.(x.*1e15)./1e15
    yic = similar(yi)
    yic2 = copy(y)
    Maths.cumtrapz!(yic, y, x)
    Maths.cumtrapz!(yic2, x[2]-x[1])
    @test isapprox(yi, yic, rtol=1e-6)
    @test isapprox(yi, yic2, rtol=1e-6)

    ω = [1e15, 2e15]'
    y = cos.(x.*ω)
    yi =  sin.(x.*ω)./ω
    yic = similar(y)
    yic2 = copy(y)
    Maths.cumtrapz!(yic, y, x)
    Maths.cumtrapz!(yic2, x[2]-x[1])
    @test isapprox(yi, yic, rtol=1e-6)
    @test isapprox(yi, yic2, rtol=1e-6)
end

@testset "series" begin
    exp_sumfunc(x, n) = x + 1/factorial(n)
    e, _, _ = Maths.aitken_accelerate(exp_sumfunc, 0, rtol=1e-10)
    e2, _, _ = Maths.converge_series(exp_sumfunc, 0, rtol=1e-10)
    @test isapprox(e, exp(1), rtol=1e-10)
    @test isapprox(e, e2, rtol=1e-10)
    geometric_sumfunc(x, n) = x + 1/2^n
    o, _, _ = Maths.aitken_accelerate(geometric_sumfunc, 0, n0=1, rtol=1e-10)
    @test isapprox(o, 1, rtol=1e-10)
    serfunc(x, n) = (x + 2/x)/2
    sqrt2, _, _ = Maths.aitken_accelerate(serfunc, 1, rtol=1e-10)
    @test isapprox(sqrt2, sqrt(2), rtol=1e-10)
end

@testset "windows" begin
    x = collect(range(-10, stop=10, length=2048))
    pl = Maths.planck_taper(x, -5, -4, 7, 8)
    @test all(pl[x .< -5] .== 0)
    @test all(pl[-4 .< x .< 7] .== 1)
    @test all(pl[8 .< x] .== 0)
    @test issorted(pl[-5 .<= x .<= -4])
    @test issorted(pl[7 .<= x .<= 8]; rev=true)
    edges = [-5., -4.5, -4., 7., 7.5, 8.]
    @test Maths.planck_taper(edges, -5, -4, 7, 8) ≈ [0, 0.5, 1, 1, 0.5, 0]
end

@testset "fwhm" begin
    fw = 0.2
    x = collect(range(-1, stop=1, length=2048))
    δx = x[2] - x[1]
    y = Maths.gauss.(x, fwhm=fw)
    @test isapprox(Maths.fwhm(x, y), fw, rtol=1e-4)
    @test isapprox(Maths.fwhm(x, y, method=:spline), fw, rtol=1e-4)
    @test Maths.fwhm(x, y, method=:spline) == Maths.fwhm(x, y, method=:spline, minmax=:max)
    @test abs(Maths.fwhm(x, y, method=:nearest) - fw) < δx

    @test_throws "Unknown FWHM method unknown" Maths.fwhm(x, y, method=:unknown)
    @test_throws "minmax has to be :min or :max" Maths.fwhm(x, y, minmax=:unknown)

    fw = 0.1
    sep = 0.5
    y = Maths.gauss.(x, fwhm=fw, x0=-sep/2) + Maths.gauss.(x, fwhm=fw, x0=sep/2)
    @test isapprox(Maths.fwhm(x, y, minmax=:min), fw, rtol=1e-4)
    @test isapprox(Maths.fwhm(x, y, method=:spline, minmax=:min), fw, rtol=1e-4)
    @test isapprox(Maths.fwhm(x, y, minmax=:max), fw+sep, rtol=1e-4)
    @test isapprox(Maths.fwhm(x, y, method=:spline, minmax=:max), fw+sep, rtol=1e-4)

    fw = 1:10
    x = collect(range(-50, 50; length=2^14))
    y = zeros((length(x), length(fw)))
    for (idx, fwi) in enumerate(fw)
        y[:, idx] .= Maths.gauss.(x; fwhm=fwi)
    end
    @test all(isapprox.(vec(Maths.fwhm(x, y; dim=1)), fw; rtol=1e-4))
    @test all(isapprox.(vec(Maths.fwhm(x, y'; dim=2)), fw; rtol=1e-4))

    hw = 1
    f(x) = Maths.gauss.(x, fwhm=2*hw)
    @test Maths.hwhm(f, 0) ≈ hw
    @test Maths.hwhm(f, 0; direction=:bwd) ≈ hw

    # Test that FWHM max still works with noise-burst pulses
    x = collect(range(-0.5, stop=1.5, length=2^14))
    y = zero(x)
    rng = MersenneTwister(123)
    for i = 1:10000
        y .+= rand(rng)*Maths.gauss.(x, x0=rand(rng), fwhm=rand(rng)/1000)
    end
    m = 1.1*maximum(y)
    y .+= m*Maths.gauss.(x, x0=-0.05, fwhm=0.05)
    y .+= m*Maths.gauss.(x, x0=1.05, fwhm=0.05)
    @test isapprox(Maths.fwhm(x, y, minmax=:max), 0.05 + 1.1, rtol=1e-4)
    @test isapprox(Maths.fwhm(x, y, minmax=:max, method=:spline), 0.05 + 1.1, rtol=1e-4)
end

@testset "CSpline" begin
    rng = MersenneTwister(791)
    x = range(0.0, 2π, length=100)
    y = sin.(x)
    spl = Maths.CSpline(x, y);
    fslow(x0) = x0 <= spl.x[1] ? 2 :
                x0 >= spl.x[end] ? length(spl.x) :
                findfirst(x -> x>x0, spl.x)
    ff = Maths.FastFinder(x)
    @test_throws "Input array for FastFinder must be sorted in ascending order." Maths.FastFinder(x[end:-1:1])
    @test_throws "Input array for FastFinder must be sorted in ascending order." Maths.FastFinder(shuffle(rng, x))
    @test_throws "Entries in input array for FastFinder must be unique." Maths.FastFinder(vcat(x[1], x))
    @test all(abs.(spl.(x) .- y) .< 5e-18)
    x2 = range(0.0, 2π, length=300)
    idcs = spl.ifun.(x2)
    idcs_slow = fslow.(x2)
    idcs_ff = ff.(x2)
    idcs_ff_bw = ff.(x2[end:-1:1])
    @test idcs == idcs_slow
    @test idcs_ff == idcs_slow
    @test idcs_ff_bw == idcs_slow[end:-1:1]
    for i = 1:10
        x2r = shuffle(rng, x2)
        @test ff.(x2r) == fslow.(x2r)
    end
    # Create new FastFinder, immediately index backwards - does this still work?
    ff = Maths.FastFinder(x)
    @test ff.(x2[end:-1:1]) == idcs_slow[end:-1:1]
    # Accuracy
    @test maximum(abs, spl.(x2) - sin.(x2)) < 5e-8
    @test abs(Maths.derivative(spl, 1.3, 1) - cos(1.3)) < 1.7e-7
    @test maximum(abs, cos.(x2) - Maths.derivative.(spl, x2, 1)) < 2.1e-6
    # Extrapolation
    ff = Maths.FastFinder(x)
    x3 = range(-0.5, 2π+0.5, length=200)
    @test ff.(x3[end:-1:1]) == fslow.(x3[end:-1:1])
    @test ff.(x3) == fslow.(x3)
    spl = Maths.CSpline(x, y; bounds_error=true)
    @test_throws DomainError spl(-0.5)
    @test_throws DomainError spl(10)
end

@testset "BSpline" begin
    x = range(0.0, 2π, length=100)
    y = sin.(x)
    spl = Maths.BSpline(x, y)
    @test all(abs.(spl.(x) .- y) .< 3.5e-16)
    x2 = range(0.0, 2π, length=300)
    @test maximum(abs, spl.(x2) - sin.(x2)) < 5e-8
    # The cubic B-spline overshoots the slope at the two endpoints.
    # Retain the positive signed limit and bound both tails.
    function check_slope(values)
        errors = cos.(x2) .- values
        @test maximum(errors) < 2.1e-6
        @test minimum(errors) > -3e-6
        @test maximum(abs, errors[2:end-1]) < 2.1e-6
    end
    # these use the actual spline derivative
    @test abs(Maths.derivative(spl, 1.3, 1) - cos(1.3)) < 1.7e-7
    check_slope(Maths.derivative.(spl, x2, 1))
    # test second derivative
    @test maximum(abs, -sin.(x2) - Maths.derivative.(spl, x2, 2)) < 2.0e-4
    # test direct finite differences
    @test abs(invoke(Maths.derivative, Tuple{Any,Any,Integer}, spl, 1.3, 1) - cos(1.3)) < 1.7e-7
    check_slope(invoke.(Maths.derivative, Tuple{Any,Any,Integer}, spl, x2, 1))
    # test roots
    yr = x.^2 .- 1.0
    splr = Maths.BSpline(x, yr)
    @test Maths.roots(splr) == [1.0]
    # test complex
    yi = sin.(x .+ π/6)
    yc = complex.(y, yi)
    splc = Maths.BSpline(x, complex.(y, yi))
    @test all(abs.(splc.(x) .- yc) .< 5e-16)
    @test maximum(abs.(splc.(x2) .- complex.(sin.(x2), sin.(x2 .+ π/6)))) < 2.6e-7
    @test abs(Maths.derivative(splc, 1.3, 1) - complex(cos(1.3), cos(1.3 + π/6))) < 2.5e-7
    @test abs(Maths.derivative(splc, 1.3, 2) - complex(-sin(1.3), -sin(1.3 + π/6))) < 2.5e-3
    # A Float64 workspace can erase this difference even though the
    # analytic derivative of the fitted spline is nonzero.
    setprecision(BigFloat, 256) do
        q = BigFloat(1.3)
        h = big"1e-40"
        @test Float64(q+h) == Float64(q-h)
        for s in (spl, splc)
            reference = Maths.derivative(s, 1.3, 1)
            @test abs(reference) > 0.1
            @test (s(q+h) - s(q-h))/(2h) ≈ reference rtol=1e-13
        end
    end
    # test Julia evaluation vs original Dierckx
    @test all(spl.(x2) .≈ spl.rspl.(x2))
    # test full spline Derivatives
    spl1 = Maths.differentiate_spline(spl, 1)
    @test maximum(abs.(cos.(x2) .- spl1.(x2))) < 5.1e-6
    spl2 = Maths.differentiate_spline(spl, 2)
    @test isapprox(-sin.(x2), spl2.(x2),  rtol=3e-5)
    spl3 = Maths.differentiate_spline(spl, 3)
    @test isapprox(-cos.(x2), spl3.(x2),  rtol=8e-4)
    # test other orders
    spl_k1 = Maths.BSpline(x, y, order=1)
    @test all(abs.(spl_k1.(x) .- y) .< 3e-16)
    @test maximum(abs, spl_k1.(x2) - sin.(x2)) < 6e-4
    spl_k2 = Maths.BSpline(x, y, order=2)
    @test all(abs.(spl_k2.(x) .- y) .< 3.4e-16)
    @test maximum(abs, spl_k2.(x2) - sin.(x2)) < 2e-5
    spl_k4 = Maths.BSpline(x, y, order=4)
    @test all(abs.(spl_k4.(x) .- y) .< 4.5e-16)
    @test maximum(abs, spl_k4.(x2) - sin.(x2)) < 2e-8
    spl_k5 = Maths.BSpline(x, y, order=5)
    @test all(abs.(spl_k5.(x) .- y) .< 4.5e-16)
    @test maximum(abs, spl_k5.(x2) - sin.(x2)) < 1.1e-10
    # check 5th order spline derivatives
    @test abs(Maths.derivative(spl_k5, 1.3, 1) - cos(1.3)) < 2e-11
    @test abs(Maths.derivative(spl_k5, 1.3, 2) + sin(1.3)) < 1.9e-8
    @test abs(Maths.derivative(spl_k5, 1.3, 3) + cos(1.3)) < 1.6e-7
    @test abs(Maths.derivative(spl_k5, 1.3, 4) - sin(1.3)) < 2e-4
    @test abs(Maths.derivative(spl_k5, 1.3, 5) - cos(1.3)) < 2e-3
end

@testset "randgauss" begin
    import Statistics: std, mean
    # Match seeded draws independently and check moments with a six
    # standard-error bound. Tuple dimensions should be preserved exactly.
    cases = ((1, 0.5, 100_000), (10, 0.1, 100_000), (-1, 0.5, 100_000),
             (1, 0.5, (250, 400)))
    @testset "$μ $σ $dims" for (μ, σ, dims) in cases
        x = Maths.randgauss(MersenneTwister(1234), μ, σ, dims)
        @test size(x) == (dims isa Tuple ? dims : (dims,))
        @test x ≈ μ .+ σ .* randn(MersenneTwister(1234), dims) rtol=1e-15
        @test abs(mean(x) - μ) < 6σ/sqrt(length(x))
        @test abs(std(x) - σ) < 6σ/sqrt(2(length(x)-1))
    end
    @test Maths.randgauss(-2, 0, 2, 3) == fill(-2, 2, 3)
end

@testset "linterp" begin
    x = range(0.0, 2π, length=100)
    y = sin.(x)
    l = Maths.LinTerp(x, y)
    @test all(abs.(l.(x) .- y) .< 3e-16)
    x2 = range(0.0, 2π, length=300)
    @test isapprox(l.(x2), sin.(x2), rtol=4e-4)
    @test Maths.linterp(0.5, 0.0, 0.0, 1.0, 1.0) ≈ 0.5
    @test Maths.linterp(1.5, 0.0, 0.0, 1.0, 1.0) ≈ 1.5
    @test Maths.linterp(-0.5, 0.0, 0.0, 1.0, 1.0) ≈ -0.5
end

@testset "gaussnorm" begin
    for power = 2:2:10
        @test Maths.gaussnorm(1, power=power) ≈ hquadrature(
            x -> Maths.gauss(x, 1; power=power), -10, 10)[1]
        @test Maths.gaussnorm(fwhm=1, power=power) ≈ hquadrature(
            x -> Maths.gauss(x; fwhm=1, power=power), -10, 10)[1]
    end
end

@testset "findpeaks" begin
    grid = Grid.RealGrid(1.0, 800e-9, (160e-9, 3000e-9), 10e-12)
    dt = grid.t[2] - grid.t[1]
    x = zeros(length(grid.t))
    FT = FFTW.plan_rfft(x, 1)
    Eω = FT * x
    positions = (-367e-15, -10e-15, 100e-15, 589e-15)
    widths = (30e-15, 3e-15, 100e-15, 200e-15)
    powers = (1e3, 1e4, 1e2, 2e3)
    for i in 1:length(positions)
        field = Fields.GaussField(λ0=800e-9, τfwhm=widths[i], power=powers[i],
                                  ϕ=[2π*i/length(widths), positions[i]])
        Eω .+= field(grid, FT)
    end
    Et = FT \ Eω
    It = Fields.It(Et, grid)
    pks = Maths.findpeaks(grid.t, It, threshold=10.0, filterfw=false)
    @test length(pks) == length(positions)
    for i in eachindex(positions)
        @test isapprox(pks[i].position, positions[i], atol=dt*1.2)
        @test isapprox(pks[i].fw, widths[i], rtol=1e-7, atol=dt*1.2)
        @test isapprox(pks[i].peak, powers[i], rtol=1e-2)
    end
end

@testset "check_spline_args" begin
    # Happy path
    x = [1.0, 2.0, 3.0]
    y = [10.0, 20.0, 30.0]
    x_out, y_out = Maths.check_spline_args(x, y)
    @test x_out == x
    @test y_out == y

    # Unsorted path
    x_unsorted = [2.0, 1.0, 3.0]
    y_unsorted = [20.0, 10.0, 30.0]
    x_out, y_out = Maths.check_spline_args(x_unsorted, y_unsorted)
    @test x_out == [1.0, 2.0, 3.0]
    @test y_out == [10.0, 20.0, 30.0]

    # Error path (adjacent duplicate)
    x_dup = [1.0, 2.0, 2.0, 3.0]
    y_dup = [10.0, 20.0, 20.0, 30.0]
    @test_throws "entries in x must be unique" Maths.check_spline_args(x_dup, y_dup)

    # Error path (non-adjacent duplicate)
    x_dup2 = [1.0, 2.0, 1.0]
    y_dup2 = [10.0, 20.0, 10.0]
    @test_throws "entries in x must be unique" Maths.check_spline_args(x_dup2, y_dup2)
end

@testset "fftfreq and rfftfreq" begin
    @testset "samples = $n" for n in (10, 11, 100, 101)
        x = collect(0.0:0.25:0.25(n-1))
        k = Maths.fftfreq(x)
        dk = 2π/(n*0.25)
        @test length(k) == n
        @test all(diff(k) .≈ dk)
        @test Maths.rfftfreq(x) ≈ (0:n÷2) .* dk
        @test k ≈ 2π .* FFTW.fftshift(FFTW.fftfreq(n, 4))
        @test iszero(k[n÷2+1]) && count(iszero, k) == 1
    end
    x_err = [0.0, 1.0, 2.0, 4.0, 5.0]
    @test_throws "x must be spaced uniformly" Maths.fftfreq(x_err)
    @test_throws "x must be spaced uniformly" Maths.rfftfreq(x_err)
end

@testset "Wigner time and frequency axes" begin
    for n in (10, 11)
        t = 3.0 .+ (0:n-1) .* 0.25
        a = cis.(2π .* 2 .* (0:n-1) ./ n) .* range(0.8, 1.2; length=n)
        times, ω, W = Maths.wigner(t, a)
        @test times == t
        @test ω == Maths.fftfreq(t)
        @test size(W) == (n, n)
        @test ω[argmax(W[:, n÷2+1])] ≈ 4π/(n*0.25)
        @test vec(sum(W; dims=1)) ./ n ≈ abs2.(a) rtol=1e-13
        @test last(Maths.wigner(t .- 3, a)) ≈ W rtol=1e-13
    end
    t = collect(1.:20.)
    times, _, W = Maths.wigner(t, complex.(t); crop=2, downsample=2)
    @test times == t[6:2:15]
    @test vec(sum(W; dims=1)) ./ length(times) ≈ abs2.(times) rtol=1e-13
    @test_throws DimensionMismatch Maths.wigner(t, complex.(t[1:end-1]))
    @test_throws ArgumentError Maths.wigner(t, complex.(t); crop=16)
end

end
