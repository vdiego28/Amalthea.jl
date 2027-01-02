using TestItems

@testitem "Rect_modes" tags=[:physics] begin
import Test: @test, @testset
import Cubature: hcubature
include("mode_normalisation.jl")
import Amalthea: RectModes
import Amalthea.PhysData: wlfreq

a = 50e-6
b = 12.5e-6

m = RectModes.RectMode(a, b, :Ar, 0.0, :Ag)

# these were checked with FEM using JCMwave
@test isapprox(Modes.Aeff(m), 1.111111111111111e-09)
@test isapprox(Modes.dB_per_m(m, wlfreq(210e-9)), 3.908368640803528, rtol=1e-2)
@test isapprox(Modes.dB_per_m(m, wlfreq(800e-9)), 0.44317059469197245, rtol=1e-2)
@test isapprox(Modes.β(m, wlfreq(800e-9)), 7852915.234685494)
@test isapprox(Modes.β(m, wlfreq(210e-9)), 29919650.305427298)

@test abs(1e9*Modes.zdw(RectModes.RectMode(a, b, :Ar, 5.0, :Ag); λmin=140e-9) - 563.5) < 1

@testset "normalisation" begin
    @testset "n=$n m=$m" for n in 1:6, m in 1:6
        check_normalisation(RectModes.RectMode(a, b, :Ar, 0., :Ag; n, m))
    end
    ω = wlfreq(800e-9)
    @test Modes.N(m, z=1) == Modes.N(m, z=0)
    @test Modes.Aeff(m, z=1) == Modes.Aeff(m, z=0)
    @test Modes.neff(m, ω, z=1) == Modes.neff(m, ω, z=0)

    afun(z) = a*(1-z/2)
    @testset "taper $axes axes" for (axes, width) in ((1, b), (2, afun))
        taper = RectModes.RectMode(afun, width, :Ar, 0., :Ag)
        for z in (0., 0.5, 1.)
            check_normalisation(taper; z)
            @test Modes.N(taper; z) ≈ Modes.N(taper)*(1-z/2)^axes
            @test Modes.Aeff(taper; z) ≈ Modes.Aeff(taper)*(1-z/2)^axes
        end
    end
end

@testset "other methods" begin
        m_x = RectModes.RectMode(a, b, :Ar, 0.0, :Ag)

        # Test modeinfo
        info = Modes.modeinfo(m_x)
        @test info[:a] == a
        @test info[:b] == b
        @test info[:n] == 1
        @test info[:m] == 1

        # Test show
        s = sprint(show, m_x)
        @test occursin("RectMode", s)
        @test occursin("pol=x", s)

        # Test field polarizations
        f_x = Modes.field(m_x, (0.0, 0.0))
        @test f_x[1] > 0
        @test f_x[2] == 0.0

        m_y = RectModes.RectMode(a, b, :Ar, 0.0, :Ag, pol=:y)
        f_y = Modes.field(m_y, (0.0, 0.0))
        @test f_y[1] == 0.0
        @test f_y[2] > 0

        # Test invalid polarization error
        @test_throws "RectMode pol must be either :x or :y" Modes.neff(RectModes.RectMode(a, b, :Ar, 0.0, :Ag, pol=:invalid), wlfreq(800e-9))

        # Test coren and clad constructors
        coren = (ω; z) -> 1.0
        m_coren = RectModes.RectMode(a, b, coren, :Ag)
        @test Modes.modeinfo(m_coren)[:a] == a
        @test Modes.neff(m_coren, wlfreq(800e-9)) ≈ Modes.neff(m_x, wlfreq(800e-9))
        @test Modes.neff(m_y, wlfreq(800e-9)) != Modes.neff(m_x, wlfreq(800e-9))
        ts = Modes.ToSpace((m_x, m_y))
        amplitudes = ComplexF64[1 2; 3 4]
        @test Modes.to_space(amplitudes, (0., 0.), ts) ≈ amplitudes/sqrt(Modes.N(m_x))
        for point in ((-a, 0.), (a, 0.), (0., -b), (0., b))
            @test all(iszero, Modes.to_space(amplitudes, point, ts))
        end
    end

end
