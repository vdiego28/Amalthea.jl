using TestItems

@testitem "Antiresonant" tags=[:physics] begin
import Test: @test, @testset, @test_throws, @test_logs
import Logging
import Amalthea: Antiresonant, Capillary, Modes
import Amalthea.PhysData: wlfreq

@testset "Zeisberger Model" begin
    a = 20e-6
    m = Capillary.MarcatiliMode(a, :Air, 0, (ω; z) -> 1.45)
    w = 0.7e-6
    arm = Antiresonant.ZeisbergerMode(a, :Air, 0, (ω; z) -> 1.45; wallthickness=w)
    arm2 = Antiresonant.ZeisbergerMode(m; wallthickness=w)

    @test Modes.N(m) == Modes.N(arm) == Modes.N(arm2)
    @test Modes.Aeff(m) == Modes.Aeff(arm) == Modes.Aeff(arm2)
    # Each field call takes one (radius, angle) pair. Broadcasting over
    # two vectors as a tuple previously evaluated just two malformed points.
    points = [(r, θ) for r in range(0, a; length=10), θ in (0., π/8, π/4, π/2, π)]
    expected = Modes.field.(m, points)
    @test expected[1, 1] ≈ [0, 1]
    @test maximum(abs, last.(expected[end, :])) < 1e-14
    @test Modes.field.(arm, points) == expected
    @test Modes.field.(arm2, points) == expected
    λ = collect(range(390e-9, stop=1450e-9, length=2^11))
    ω = wlfreq.(λ)
    @test all(Modes.neff.(arm, ω) .== Modes.neff.(arm2, ω))

    @test Modes.neff(arm, 2.5e15) ≈ 0.9999193518567425 + 1.87925966056515e-6im
    arm = Antiresonant.ZeisbergerMode(a, :Air, 0, (ω; z) -> 1.45; wallthickness=w, loss=false)
    @test real(Modes.neff(arm, 2.5e15)) ≈ 0.9999193518567425 rtol=1e-14
    @test iszero(imag(Modes.neff(arm, 2.5e15)))
    arm = Antiresonant.ZeisbergerMode(a, :Air, 0, (ω; z) -> 1.45; wallthickness=w, loss=0.5)
    @test Modes.neff(arm, 2.5e15) ≈ 0.9999193518567425 + 0.5*1.87925966056515e-6im
    @test_throws ArgumentError Antiresonant.ZeisbergerMode(a, :Air, 0; wallthickness=w, loss=0.5im)
end

##
@testset "Vincetti Model" begin
    t = 1e-6
    r_ext = 10e-6
    δ = 5e-6 # tube spacing
    n = 1.44
    N = 8 # number of tubes

    Rco = Antiresonant.getRco(r_ext, N, δ)

    @test 2(Rco+r_ext)*sin(π/N) ≈ δ + 2r_ext
    @test Antiresonant.getδ(Rco, r_ext, N) ≈ δ
    @test Antiresonant.getr_ext(Rco, N, δ) ≈ r_ext

    cladn  = (ω; z) -> 1.44


    m = Antiresonant.VincettiMode(Rco; wallthickness=t, tube_radius=r_ext, Ntubes=N, cladn)

    F = collect(range(0.4, 4.2, 2^14))
    λ = @. 2t/F*sqrt(n^2-1)

    scale = 0.5
    msc = Antiresonant.VincettiMode(Rco; wallthickness=t, tube_radius=r_ext, Ntubes=N, cladn,
                                        loss=scale)
    loss = Modes.α.(m, wlfreq.(λ))
    @test all(isfinite, loss) && maximum(loss) > 0
    @test Modes.α.(msc, wlfreq.(λ)) ≈ scale*loss
    m0 = Antiresonant.VincettiMode(Rco; wallthickness=t, tube_radius=r_ext, Ntubes=N, cladn,
                                        loss=false)
    @test all(Modes.α.(m0, wlfreq.(λ)) .== 0)

    @test Modes.neff(m, wlfreq(1030e-9)) ≈ 0.9998598623672965 + 3.4579455755137454e-8im

    @test Modes.dimlimits(m) == Modes.dimlimits(m.m)

    # make sure loss values are real - see https://github.com/LupoLab/Amalthea-Rust.jl/issues/288
    t = 148e-9
    N = 6
    r_ext = 1.5e-6
    Rco = 3e-6
    gas = :Ar
    pres = 80.0
    # For six tubes the gap is Rco - r_ext. Test a clear overlap
    # without relying on the sign of roundoff at exact contact.
    @test_logs (:warn, r"negative gap") min_level=Logging.Warn begin
        Antiresonant.VincettiMode(Rco, gas, pres; wallthickness=t, tube_radius=4e-6, Ntubes=N)
    end
    m = @test_logs min_level=Logging.Warn begin
        Antiresonant.VincettiMode(Rco, gas, pres; wallthickness=t, tube_radius=r_ext, Ntubes=N)
    end
    db = Modes.dB_per_m(m, wlfreq(515e-9))
    @test isreal(db) && isfinite(db) && real(db) >= 0
end
end
