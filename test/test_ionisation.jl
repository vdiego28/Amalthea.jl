using TestItems

@testitem "Ionisation" tags=[:physics] begin
import Test: @test, @testset
using Amalthea
import NumericalIntegration: integrate, SimpsonEven
import QuadGK: quadgk
import Logging: with_logger, NullLogger

@test Ionisation.ionrate_ADK(:He, 1e10) ≈ 2*1.2416371415312408e-18
@test Ionisation.ionrate_ADK(:He, 2e10) ≈ 2*1.0772390893742478
@test Ionisation.ionrate_ADK(:HeB, 2e10) ≈ 2*1.0772390893742478
@test Ionisation.ionrate_ADK(:Ar , 7e9) ≈ 2*2.4422306306649472e-08
@test Ionisation.ionrate_ADK(:Ar , 8e9) ≈ 2*4.494711488416766e-05

E = collect(range(1e9, 1e11; length=32))
@test Ionisation.ionrate_ADK(:He, E) == Ionisation.ionrate_ADK(:He, -E)

@test isapprox(Ionisation.ionrate_PPT(:He, 800e-9, 1e10; dipole_corr=false), 2*1.40432138471583e-5, rtol=1e-3)
@test isapprox(Ionisation.ionrate_PPT(:He, 800e-9, 1.3e10; dipole_corr=false), 2*0.04517809797503506, rtol=1e-3)

@testset "PPT rate for a fixed oxygen ionisation potential" begin
    Ip = 12.063 * PhysData.electron
    fields = [7e9, 1e10, 2e10, 4e10]
    direct = Ionisation.ionrate_PPT(Ip, 800e-9, 1, 0, fields; Δα=0.0)
    average = Ionisation.ionrate_PPT(Ip, 800e-9, 1, 0, fields; Δα=0.0, cycle_average=true)
    @test all(isfinite, direct) && all(>(0), direct) && all(diff(direct) .> 0)
    for opts in ((;), (; Δα=0, α_ion=0), (; Δα=missing, α_ion=missing),
                 (; Δα=0f0, α_ion=0f0, sum_tol=big"1e-6"))
        rate = Ionisation.IonRatePPT(Ip, 800e-9, 1, 0; opts...)
        out = fill(NaN, length(fields))
        rate(out, fields)
        @test out == direct
        @test rate.Δα == rate.α_ion_au == 0.0
    end
    shifted = Ionisation.IonRatePPT(Ip, 800e-9, 1, 0; Δα=1e-40)
    @test shifted.Δα == 1e-40
    @test abs(shifted(fields[2]) / direct[2] - 1) > 1e-3
    dipole = Ionisation.IonRatePPT(Ip, 800e-9, 1, 0; α_ion=PhysData.au_polarisability)
    @test dipole.(fields) ./ direct ≈ exp.(-2 .* fields ./ PhysData.au_Efield) rtol=1e-13
    rate = Ionisation.IonRatePPT(:Ar, 800e-9)
    @test rate.Δα == PhysData.polarisability_difference(:Ar) != 0.0
    @test rate.α_ion_au ≈ PhysData.polarisability(:Ar, true; unit=:atomic)
    fast = Ionisation.IonRatePPTAccel(Ip, 800e-9, 1, 0; cache=false, N=256, Emax=last(fields))
    @test fast(last(fields)) ≈ last(direct) rtol=1e-12
    barrier = (2Ip / PhysData.au_energy)^(3/2) * PhysData.au_Efield
    @test all(isapprox.(average ./ direct, sqrt.(3fields ./ (π * barrier)); rtol=1e-13))
end

@testset "PPT auxiliary function m=$m" for m in 0:2
    # Substitute s = x-y in the defining integral. Combining exponentials
    # keeps the reference finite even beyond the hypergeometric branch.
    @test Ionisation.φ(m, 0.0) == 0
    for x in (1e-3, 1.0, 8.0, 26.0, nextfloat(26.0), 52.0)
        reference, err = quadgk(0.0, x; rtol=2e-13) do s
            v = s * (2x - s)
            v^m * exp(-v)
        end
        @test reference > 0 && err <= 2e-13reference
        @test Ionisation.φ(m, x) ≈ reference rtol=1e-12
        if m != 0
            @test Ionisation.φ(-m, x) ≈ reference rtol=1e-12
        end
    end
end

@testset "PPT sum convergence at 1800 nm" begin
    # As in the visual convergence example, sample 10^12 through 10^16 W/cm².
    fields = Tools.intensity_to_field.(10.0 .^ (16:20))
    rates(tol) = Ionisation.ionrate_PPT(:He, 1800e-9, fields; sum_tol=tol)
    reference = rates(1e-12)
    @test all(isfinite, reference) && all(>(0), reference)
    errors = map([1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6]) do tol
        maximum(abs.(rates(tol) ./ reference .- 1))
    end
    @test all(diff(errors) .< 0)
    # sum_tol controls one increment. At high intensity many terms contribute.
    @test first(errors) > 0.1
    @test last(errors) < 5e-3
end

Emin = 1e9
Emax = 1e11
N = 2^9
E = collect(range(Emin, Emax, N))
rate = Ionisation.ionrate_PPT.(:He, 800e-9, E)
# Exercise the actual uniform-grid selector against a search, including
# off-grid points. The old hand-coded index matched only at the knots.
refindex(x) = clamp(searchsortedlast(E, x)+1, 2, length(E))
uniform = Maths.CSpline(E, rate)
reference = Maths.CSpline(E, rate, refindex)
midpoints = (E[1:end-1] .+ E[2:end]) ./ 2
@test uniform.ifun.(midpoints) == refindex.(midpoints)
@test uniform.(midpoints) == reference.(midpoints)
@test uniform.(E) ≈ reference.(E)
@test uniform.(E) ≈ rate

ratefun = Ionisation.IonRatePPTAccel(:He, 800e-9; cache=false)
out = ratefun.(E)
@test all(isapprox.(out, rate, rtol=1e-2))

outneg = ratefun.(-E)
@test out == outneg
@test all(isfinite, out) && maximum(out) > 0
@test ratefun(prevfloat(ratefun.Emin)) == ratefun(0.0) == 0
@test ratefun(ratefun.Emax) == ratefun(-1.1ratefun.Emax) > 0
@test ratefun(1.1ratefun.Emax) == ratefun(ratefun.Emax)

##
@testset "cycle-averaging $gas" for gas in (:He, :Ar, :Xe)

    bsi = Tools.field_to_intensity(
        Ionisation.barrier_suppression(
            PhysData.ionisation_potential(gas),
            1))
    isy = 10 .^ collect(16:0.1:log10(bsi))
    E0 = Tools.intensity_to_field.(isy)

    t = collect(range(0, 2π; length=2^12))
    Et = sin.(t)

    adk_avg = zero(E0)
    rf! = Ionisation.IonRateADK(gas)
    out = zero(Et)
    for (idx, E0i) in enumerate(E0)
        rf!(out, E0i*Et)
        adk_avg[idx] = 1/2π * integrate(t, out, SimpsonEven())
    end

    adk_avg_kw = Ionisation.ionrate_ADK.(gas, E0; cycle_average=true)
    @test !isempty(E0) && maximum(adk_avg) > 0
    @test all(isfinite, adk_avg) && all(>=(0), adk_avg)
    @test all(isapprox.(adk_avg, adk_avg_kw; rtol=0.05))
    @test last(adk_avg) < 0.9Ionisation.ionrate_ADK(gas, last(E0))
end

@testset "PPT forwarding $gas" for gas in (:He, :Ne, :Ar, :Kr, :Xe)
    λ0 = 800e-9
    common = (;cache=false, N=2^12)
    defaults = (;common..., stark_shift=true, dipole_corr=true, sum_tol=1e-6,
                sum_integral=false, msum=true, occupancy=2)
    changed = (;common..., stark_shift=false, dipole_corr=false, sum_tol=1e-4,
               sum_integral=true, msum=false, occupancy=4)
    function from_interface(options)
        transform = with_logger(NullLogger()) do
            Interface.prop_capillary_args(100e-6, 1, gas, 1;
                λ0, τfwhm=10e-15, energy=1e-6, shotnoise=false,
                λlims=(200e-9, 4e-6), trange=0.5e-12, PPT_options=Dict(pairs(options)))[4]
        end
        plasma = only(filter(r -> r isa Nonlinear.PlasmaCumtrapz, transform.resp))
        @test plasma.ratefunc isa Ionisation.IonRatePPTAccel
        return plasma.ratefunc
    end
    custom, default = from_interface(changed), from_interface(common)
    for (actual, options) in ((custom, changed), (default, defaults))
        expected = Ionisation.IonRatePPTAccel(gas, λ0; options...)
        @test actual.spline.x == expected.spline.x
        @test actual.spline.y == expected.spline.y
    end
    field = 0.5min(custom.Emax, default.Emax)
    @test custom(field) > 0 && default(field) > 0
    @test !isapprox(custom(field), default(field); rtol=1e-3)
end

@testset "preionisation" begin
    function setup(fraction)
        with_logger(NullLogger()) do
            Interface.prop_capillary_args(265e-6, 0.01, :He, 0.1;
                λ0=800e-9, trange=70e-15, λlims=(100e-9,6e-6), shotnoise=false,
                τfwhm=6e-15, energy=1.5e-3, preionfrac=fraction,
                PPT_options=Dict(:cache => false, :N => 2^12))
        end
    end
    for fraction in (1.01, -0.001, NaN)
        err = try
            setup(fraction)
            nothing
        catch e
            e
        end
        @test err isa DomainError
        @test isequal(err.val, fraction)
        @test occursin("preionfrac", err.msg)
    end
    for fraction in (0.0, 0.25, 1.0)
        plasma = setup(fraction)[4].resp[2]
        field = zeros(length(plasma.rate))
        Nonlinear.PlasmaScalar!(plasma, field)
        @test all(==(fraction), plasma.fraction)
        @test all(iszero, plasma.P)
    end
end

end
