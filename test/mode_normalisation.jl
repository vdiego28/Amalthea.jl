# Use each test's cubature backend and raw, unnormalised field. Integrating
# Modes.absE would reuse Modes.N, one of the quantities under test.
import Amalthea: Modes
import Amalthea.PhysData: ε_0, μ_0

function check_normalisation(mode; z=0, rtol=sqrt(eps()))
    geometry, lo, hi = Modes.dimlimits(mode; z)
    function integral(power)
        value, err = hcubature(lo, hi) do point
            jacobian = geometry == :polar ? point[1] : 1.0
            jacobian * sum(abs2, Modes.field(mode, point; z))^power
        end
        @test isfinite(value) && value > 0
        @test 0 <= err < 2e-8 * value
        return value
    end
    I₂, I₄ = integral(1), integral(2)
    normalisation = 0.5sqrt(ε_0/μ_0)*I₂
    @test Modes.N(mode; z) ≈ normalisation rtol=rtol
    @test Modes.Aeff(mode; z) ≈ I₂^2/I₄ rtol=rtol

    # Off-axis coordinates exercise both components and the z captured by a taper.
    point = lo .+ (0.37, 0.23) .* (hi .- lo)
    raw = Modes.field(mode, point; z)
    expected = raw ./ sqrt(normalisation)
    @test Modes.field(mode; z)(point) == raw
    @test Modes.Exy(mode; z)(point) ≈ expected rtol=rtol
    @test Modes.absE(mode; z)(point) ≈ sqrt(sum(abs2, expected)) rtol=rtol
end
