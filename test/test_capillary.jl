using TestItems

@testitem "Capillary" tags=[:physics] begin
import Test: @test, @testset
import Amalthea.Modes: hcubature
import Amalthea: Capillary
include("mode_normalisation.jl")
import Amalthea.PhysData: ref_index_fun
import Amalthea.PhysData: wlfreq

@testset "loss" begin
    λ = 800e-9
    ω = wlfreq(λ)
    a = 125e-6
    m = Capillary.MarcatiliMode(a, :HeB, 1.0, model=:reduced)
    @test isapprox(Capillary.losslength(m, ω), 7.0593180702769, rtol=1e-5)
    @test isapprox(Capillary.dB_per_m(m, ω), 0.6152074146252722, rtol=1e-5)
    @test Capillary.dB_per_m(m, ω) ≈ 8*Capillary.dB_per_m(Capillary.MarcatiliMode(2a, :HeB, 1.0, model=:reduced), ω)
end

@testset "normalisation" begin
    a = 125e-6
    @testset "HE$n$m" for n in 1:8, m in 1:8
        check_normalisation(Capillary.MarcatiliMode(a, :HeB, 1.0; n, m); rtol=1e-7)
    end
    @testset "$kind" for kind in (:TE, :TM)
        check_normalisation(Capillary.MarcatiliMode(a, :HeB, 1.0; n=0, kind))
    end
    radius(z) = a*(1-z/2)
    taper = Capillary.MarcatiliMode(radius, :HeB, 1; loss=false, model=:full)
    @testset "taper at $z" for z in (0.0, 0.5, 1.0)
        check_normalisation(taper; z)
        @test Modes.N(taper; z) ≈ Modes.N(taper)*(radius(z)/a)^2
        @test Modes.Aeff(taper; z) ≈ Modes.Aeff(taper)*(radius(z)/a)^2
    end
end

@testset "β, α" begin
    ω = wlfreq.(range(70e-9, 7300e-9; length=128))
    @testset "$pressure bar" for pressure in (1.0, 10.0, 50.0)
        mode = Capillary.MarcatiliMode(125e-6, :HeB, pressure; model=:reduced)
        for values in (Capillary.β.(mode, ω), Capillary.α.(mode, ω))
            @test all(isfinite, values) && all(isreal, values)
            @test any(!iszero, values)
        end
    end
end

@testset "ZDW/Aeff" begin
    @test abs(1e9*Capillary.zdw(Capillary.MarcatiliMode(125e-6, :HeB, 0.4, model=:reduced)) - 379) < 1
    @test abs(1e9*Capillary.zdw(Capillary.MarcatiliMode(75e-6, :HeB, 5.9, model=:reduced)) - 562) < 1
    @test Capillary.Aeff(Capillary.MarcatiliMode(75e-6, :HeB, 1.0, model=:reduced)) ≈ 8.42157534886545e-09
end


@testset "dispersion" begin
    # tests based on symbolic results in symbolic_marcatilli.py
    # here we're using the argon ref. index from Börzsönyi et al.
    m = Capillary.MarcatiliMode(50e-6, :ArB, 2.0, model=:reduced, T=294.0)
    ω = wlfreq(800e-9)
    @test isapprox(Capillary.β(m, ω), 7857866.63899973, rtol=1e-15)
    @test isapprox(Capillary.dispersion(m, 1, ω), 3.33744405855838e-9, rtol=1e-13)
    @test isapprox(Capillary.dispersion(m, 2, ω), -1.68187063100098e-29, rtol=3e-7)
    @test isapprox(Capillary.dispersion(m, 3, ω), 8.44025458282146e-44, rtol=2e-6)
    @test isapprox(Capillary.dispersion(m, 4, ω), -1.13289638668388e-58, rtol=8e-6)
    @test isapprox(Capillary.dispersion(m, 5, ω), 2.45046358889987e-73, rtol=2e-4)
    @test isapprox(Capillary.zdw(m), 7.289431065526978e-07, rtol=1e-7)

    rfg = ref_index_fun(:ArB, 2.0, 294.0)
    coren = (ω; z) -> rfg(wlfreq(ω))
    cladn = (ω; z) -> 1.45
    m = Capillary.MarcatiliMode(50e-6, 1, 1, :HE, 0.0, coren, cladn)
    @test isapprox(Capillary.β(m, ω), 7857865.68069111, rtol=1e-15)
    @test isapprox(Capillary.dispersion(m, 1, ω), 3.33744357233436e-9, rtol=1e-13)
    @test isapprox(Capillary.dispersion(m, 2, ω), -1.68088637707608e-29, rtol=7e-7)
    @test isapprox(Capillary.dispersion(m, 3, ω), 8.43560292665704e-44, rtol=1e-6)
    @test isapprox(Capillary.dispersion(m, 4, ω), -1.13224034494362e-58, rtol=1e-5)
    @test isapprox(Capillary.dispersion(m, 5, ω), 2.44896931597213e-73, rtol=1e-4)
    @test isapprox(Capillary.zdw(m), 7.289459086128214e-07, rtol=1e-8)
    @test isapprox(Capillary.α(m, ω), 2.21505826015050, rtol=1e-14)

    rfg = ref_index_fun(:ArB, 2.0, 294.0)
    coren = (ω; z) -> rfg(wlfreq(ω))
    cladn = (ω; z) -> 0.036759+im*5.5698
    m = Capillary.MarcatiliMode(50e-6, 1, 1, :HE, 0.0, coren, cladn)
    @test isapprox(Capillary.β(m, ω), 7857863.68326066, rtol=1e-15)
    @test isapprox(Capillary.dispersion(m, 1, ω), 3.33744527275634e-9, rtol=1e-13)
    @test isapprox(Capillary.dispersion(m, 2, ω), -1.89802237417366e-29, rtol=2e-7)
    @test isapprox(Capillary.dispersion(m, 3, ω), 8.80530032930868e-44, rtol=7e-7)
    @test isapprox(Capillary.dispersion(m, 4, ω), -1.21092167154788e-58, rtol=1e-5)
    @test isapprox(Capillary.dispersion(m, 5, ω), 2.64991510536236e-73, rtol=5e-5)
    @test isapprox(Capillary.zdw(m), 7.225347947615157e-07, rtol=2e-8)
    @test isapprox(Capillary.α(m, ω), 0.0290115706883820, rtol=1e-14)
    @test Capillary.Aeff(Capillary.MarcatiliMode(75e-6, :HeB, 1.0)) ≈ 8.42157534886545e-09
end

@testset "to_space" begin
    ms = (Capillary.MarcatiliMode(125e-6, :HeB, 1.0),
          Capillary.MarcatiliMode(125e-6, :HeB, 1.0, m=2, ϕ=π/2))
    components = :xy
    xs = (10e-6, π/7)
    ts = Modes.ToSpace(ms, components=components)
    # Distinct modal amplitudes and a sentinel catch swapped columns or a
    # no-op in-place implementation. The reference is the explicit mode sum.
    Emω = [complex(i/8192, -j) for i in 1:8192, j in 1:2]
    expected = [sum(Emω[i,j]*Modes.field(ms[j], xs)[pol]/sqrt(Modes.N(ms[j]))
                    for j in 1:2) for i in axes(Emω, 1), pol in 1:2]
    Erω = fill(complex(NaN, NaN), size(expected))
    Modes.to_space!(Erω, Emω, xs, ts)
    @test Erω ≈ expected rtol=1e-14
    @test Modes.to_space(Emω, xs, ts) == Erω
    @test Modes.to_space(Emω, xs, ms; components) == Erω
    for (i, component) in enumerate((:x, :y))
        @test Modes.to_space(Emω, xs, ms; components=component) ≈ expected[:, i:i] rtol=1e-14
    end
    Modes.to_space!(Erω, Emω, (125e-6, 0), ts)
    @test all(iszero, Erω)
    @test_throws "polar coordinate r" Modes.to_space!(Erω, Emω, (-1e-6, 0), ts)
    @test_throws "number of modes" Modes.to_space!(Erω, Emω[:, 1:1], xs, ts)
    @test_throws "number of output fields" Modes.to_space!(Erω[:, 1:1], Emω, xs, ts)
    @test_throws "not recognised" Modes.ToSpace(ms; components=:unknown)
end

@testset "negative numbers" begin
    m = Capillary.MarcatiliMode(125e-6; kind=:HE, n=-1, m=1)
    @test m.n == -1
    @test m.m == 1
    @test isapprox(m.unm, 5.136, rtol=1e-4) # Number from Marcatili paper
    @test Capillary.mode_string(m) == "HE₋₁₁"
end

end
