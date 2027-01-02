using TestItems

@testitem "Tools" tags=[:fields] begin
import Test: @test, @testset
import Amalthea: Capillary, Tools, Modes, PhysData, SimpleFibre

@testset "Params" begin
m = Capillary.MarcatiliMode(125e-6, :HeB, 0.4, model=:reduced)
p = Tools.params(300e-6, 10e-15, 800e-9, m, :HeB, P=0.4)
# compare to Pufe
@test isapprox(p.N, 2.239, rtol=1e-3)
@test isapprox(p.Lfiss, 1.768, rtol=1e-3)
@test isapprox(p.zdw, 378.8e-9, rtol=1e-2)
@test isapprox(p.P0/p.Pcr, 0.0398, rtol=2e-2)
# test backup zdw method
p = Tools.capillary_params(6e-9, 20e-15, 800e-9, 14e-6, :Kr, P=15.0)
@test isapprox(p.zdw, 7.693023014958748e-7, rtol=1e-7)
end

@testset "Soliton shape forwarding" begin
    P0 = 2.5e9
    τfw = 30e-15
    γ = 1.2e-6
    β2 = -2.3e-26
    for shape in (:sech, :gauss)
        width = shape == :sech ? τfw/(2acosh(sqrt(2))) : τfw/sqrt(4log(2))
        length_d = width^2/abs(β2)
        N = sqrt(length_d * P0 * γ)
        @test Tools.Ld(τfw, β2; shape) ≈ length_d
        @test Tools.Lnl(P0, γ) ≈ inv(P0 * γ)
        @test Tools.getN(P0, τfw, γ, β2, shape=shape) ≈ N
        @test Tools.Lfiss(P0, τfw, γ, β2, shape=shape) ≈
              length_d/N
    end
    @test Tools.getN(P0, τfw, γ, β2, shape=:gauss) !=
          Tools.getN(P0, τfw, γ, β2, shape=:sech)
end

@testset "Peak power and soliton parameters from intensity FWHM" begin
    E, τfw = 300e-6, 10e-15
    for shape in (:gauss, :sech)
        width = shape == :gauss ? τfw / sqrt(4log(2)) : τfw / (2acosh(sqrt(2)))
        power = shape == :gauss ? E/τfw * sqrt(4log(2)/π) : E/τfw * acosh(sqrt(2))
        p = Tools.capillary_params(E, τfw, 800e-9, 125e-6, :He; P=1.0, shape)
        length_d = width^2 / abs(p.β2)
        order = sqrt(length_d * p.γ * power)
        @info "Pulse parameters" shape p.P0 p.N p.Lfiss
        @test Tools.E_to_P0(E, τfw; shape) ≈ power rtol=1e-14
        @test p.P0 ≈ power rtol=1e-14
        @test p.Ld ≈ length_d rtol=1e-14
        @test p.N ≈ order rtol=1e-14
        @test p.Lfiss ≈ length_d/order rtol=1e-14
    end
    @test Tools.E_to_P0(E, τfw) == Tools.E_to_P0(E, τfw; shape=:sech)
    @test_throws "shape must be one of" Tools.E_to_P0(E, τfw; shape=:invalid)
end

@testset "RDW phasematching" begin
a = 125e-6
gas = :He
pressure = 1
λ0 = 800e-9

λRDW = Tools.λRDW(a, gas, pressure, λ0)
@test abs(λRDW - 188e-9) < 1e-9
@test Tools.pressureRDW(a, gas, λRDW, λ0) ≈ pressure

ω0 = PhysData.wlfreq(λ0)
for (P, expected) in ((0.025, 154.6123163e-9), (0.05, 205.0684167e-9))
    m = Capillary.MarcatiliMode(a, :Ar, P)
    λ = Tools.λRDW(a, :Ar, P, λ0)
    @test λ ≈ expected atol=1e-15
    @test Tools.λRDW(m, m, λ0; λlims=(720e-9, 110e-9)) ≈ λ rtol=1e-10
    ω = PhysData.wlfreq(λ)
    residual = Modes.β(m, ω) - Modes.β(m, ω0) - Modes.dispersion(m, 1, ω0)*(ω-ω0)
    @info "Argon phase match" P λ residual
    @test abs(residual) <= 1e-6
    @test ismissing(Tools.λRDW(m, λ0; λlims=(104e-9, 107e-9)))
    @test ismissing(Tools.λRDW(m, λ0; λlims=(300e-9, 500e-9)))
end
for P in (0.5, 1.0, 2.5)
    @test ismissing(Tools.λRDW(a, :Ar, P, λ0))
end
# Two different linear dispersion curves intersect at twice the pump frequency.
pump = SimpleFibre.SimpleMode(ω0, [1e6, 2e-9])
wave = SimpleFibre.SimpleMode(ω0, [1e6 + 1e-9*ω0, 1e-9])
λ = Tools.λRDW(wave, pump, λ0)
@test λ ≈ λ0/2 rtol=1e-13
@test abs(Modes.β(wave, PhysData.wlfreq(λ)) - (1e6 + 2e-9*ω0)) <= 1e-6
@test Tools._rdw_root(x -> (x-0.24)*(x-0.86), (0.0, 1.0)) ≈ 0.86
@test Tools._rdw_root(x -> x > 0.8 ? throw(DomainError(x)) : x-0.4, (0.0, 1.0)) ≈ 0.4
# A discontinuity encountered first must not hide a later valid crossing.
@test Tools._rdw_root(x -> x > 0.73 ? -1.0 : x - 0.31, (0.0, 1.0)) ≈ 0.31
@test ismissing(Tools._rdw_root(x -> x < 0.7 ? -1.0 : 1.0, (0.0, 1.0)))
@test ismissing(Tools._rdw_root(x -> abs(x-0.5) < 0.01 ? NaN : x-0.5, (0.0, 1.0)))
end

end
