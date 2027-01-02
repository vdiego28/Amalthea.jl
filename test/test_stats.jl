using TestItems

@testitem "Stats" tags=[:io] begin
using Amalthea
import Test: @test, @testset, @test_throws
import HCubature: hquadrature
import SpecialFunctions: besselj
import FunctionZeros: besselj_zero

@testset "Mixture statistics use species rows" begin
    gas = [1. 2. 0.; 4. 8. 0.]
    electrons = [0.1 0.4 0.; 0.8 0.8 0.]
    fractions = Plotting._ionisation_fraction(electrons, gas)
    @test fractions[:, 1:2] ≈ [10. 20.; 20. 10.]
    @test all(isnan, fractions[:, 3])
    for (e, g) in ((vec(sum(electrons; dims=1)), gas), (electrons, vec(sum(gas; dims=1))))
        total = Plotting._ionisation_fraction(e, g)
        @test total[1:2] ≈ [18., 12.]
        @test isnan(total[3])
    end
    @test Plotting._species_labels(gas, nothing) == ["Species 1", "Species 2"]
    @test Plotting._species_labels(gas, (:Ar, :Kr)) == ["Ar", "Kr"]
    @test_throws DimensionMismatch Plotting._species_labels(gas, [:Ar])
    @test_throws DimensionMismatch Plotting._ionisation_fraction(electrons, gas[1:1, :])
end

struct DispersionBranches <: Modes.AbstractMode
    delayed::Bool
end

function Modes.dispersion_func(m::DispersionBranches, order; z=0.0)
    order == 2 || error("expected second-order dispersion")
    function β2(ω)
        λ = PhysData.wlfreq(ω) * 1e9
        if m.delayed
            return z == 0 ? 1e-30 : (λ-900)*1e-30
        elseif z == 0
            return (λ-700)*1e-30
        elseif z == 2
            return (λ-1550)*1e-30
        end
        return (λ-(700+5z)) * (λ-1200) * 1e-30
    end
end

@testset "Zero-dispersion branches, bounds and recovery" begin
    m, delayed = DispersionBranches(false), DispersionBranches(true)
    bounds = (; λmin=600e-9, λmax=1400e-9)
    @test ismissing(Modes.zdw(delayed; bounds...))
    @test ismissing(Modes.zdw(m, 700e-9; z=2, bounds...))
    @test ismissing(Modes.zdw(m, NaN))
    @test ismissing(Modes.zdw(m, -700e-9))
    @test Modes.zdw(m; z=1, λmin=1000e-9, λmax=1400e-9) ≈ 1200e-9
    @test Modes.zdw(m, 700e-9; z=1, bounds...) ≈ 705e-9 rtol=1e-6
    single, multi = Stats.zdw(m; bounds...), Stats.zdw((m, delayed); bounds...)
    d = Dict{String,Any}()
    for z in 0:3
        single(d, nothing, nothing, z, 0.0)
        value = d["zdw"]
        multi(d, nothing, nothing, z, 0.0)
        first, second = d["zdw"]
        @test isequal(value, first)
        if z == 2
            @test isnan(first)
        else
            @test first ≈ (700+5z)*1e-9 rtol=1e-6
        end
        @test z == 0 ? isnan(second) : isapprox(second, 900e-9; rtol=1e-6)
    end
end

struct FittedDispersion <: Modes.AbstractMode end

function Modes.dispersion_func(::FittedDispersion, order; z=0.0)
    order == 2 || error("expected second-order dispersion")
    function β2(ω)
        λ = PhysData.wlfreq(ω) * 1e9
        cutoff = z == 0 ? 400 : z == 2 ? 701 : 699.95
        if λ < cutoff
            z == 3 && return NaN
            z == 4 && error("invalid model")
            throw(DomainError(λ, "outside fitted interval"))
        end
        return (λ-700)*1e-30
    end
end

@testset "Dispersion crossing at the fitted boundary" begin
    # At z=1 and z=3 the 700 nm crossing lies within the fit, while
    # the usual lower sign probe at 699.93 nm lies outside it.
    track = Stats.zdw(FittedDispersion(); λmin=450e-9, λmax=850e-9)
    d = Dict{String,Any}()
    for z in 0:3
        track(d, nothing, nothing, z, 0.0)
        @test z == 2 ? isnan(d["zdw"]) : isapprox(d["zdw"], 700e-9; rtol=1e-6)
    end
    @test_throws "invalid model" track(d, nothing, nothing, 4, 0.0)
end

@testset "Helium gradient near vacuum" begin
    modes = Interface.makemode_s(4, 1.5, 125e-6, :He, (0.8, 0.0),
                                 PhysData.roomtemp, :full, true, false)
    single, multi = Stats.zdw(modes[4]), Stats.zdw(modes)
    d = Dict{String,Any}()
    for j in (0, 2039, 2040, 2041, 2042, 2043, 2044, 2048, 2049, 0)
        z = 1.5j/2048
        single(d, nothing, nothing, z, 0.0)
        λ = d["zdw"]
        multi(d, nothing, nothing, z, 0.0)
        @test isequal(λ, d["zdw"][4])
        @test all(x -> isnan(x) || 100e-9 <= x <= 3000e-9, d["zdw"])
        if j >= 2048
            @test isnan(d["zdw"][2])
        else
            @test isfinite(λ)
            β2 = Modes.dispersion_func(modes[4], 2; z)
            @test β2(PhysData.wlfreq(λ-0.2e-9)) > 0 > β2(PhysData.wlfreq(λ+0.2e-9))
            if j in (0, 2040)
                @test λ ≈ Modes.zdw(modes[4]; z) rtol=1e-5
            end
        end
    end
end

@testset "Resolve neighbouring crossings of a graded capillary" begin
    modes = Interface.makemode_s(4, 1.5, 125e-6, :He, (0.8, 0.0),
                                 PhysData.roomtemp, :full, true, false)
    # Retain the vacuum term and use an independent narrow three-point
    # difference. The cladding table has several zeros within a few nm.
    function direct(m, z, λ)
        setprecision(BigFloat, 256) do
            ω = 2big(π)*PhysData.c/λ
            h = ω/100000
            β(w) = w/PhysData.c * real(Capillary.neff(m, w; z))
            Float64((β(ω+h) - 2β(ω) + β(ω-h))/h^2)
        end
    end
    # Accepted positions in the 1.5 m helium VUV example. The fourth
    # mode follows a close pair until it disappears. The second moves
    # across several roots in the last step inside the guide.
    for (i, positions) in (
            (4, ((1.4914383004852116, 122.55), (1.4935590477323804, 122.04),
                 (1.4941083908243395, 121.90), (1.4946887226183185, 121.74),
                 (1.4952905821911522, 121.58), (1.4959268438584132, 119.65))),
            (2, ((1.499241335162144, 130.89), (1.4998165557772696, 119.59))))
        m = modes[i]
        track = Stats.zdw(m)
        d = Dict{String,Any}()
        for (z, nm) in positions
            track(d, nothing, nothing, z, 0.0)
            λ = d["zdw"]
            @test isapprox(λ*1e9, nm; atol=0.01)
            @test direct(m, z, λ*0.9999) > 0 > direct(m, z, λ*1.0001)
        end
    end
    # Last in-guide positions from two adaptive runs. The pressure is
    # lower at the second position and only two modes still cross.
    track = Stats.zdw(modes)
    d = Dict{String,Any}()
    for (z, n) in ((1.4998165557772696, 3), (1.4999476287049005, 2))
        track(d, nothing, nothing, z, 0.0)
        @test findall(isnan, d["zdw"]) == (n+1:4)
        for i in 1:n
            λ = d["zdw"][i]
            @test direct(modes[i], z, λ*0.9999) > 0 > direct(modes[i], z, λ*1.0001)
        end
        for i in n+1:4
            @test all(λ -> direct(modes[i], z, λ) < 0, (100e-9, 120e-9, 800e-9, 3000e-9))
        end
    end
    track(d, nothing, nothing, 0.0, 0.0)
    @test all(isfinite, d["zdw"])
    core, _ = Capillary.gradient(:He, 1.5, 0.8, 0.0)
    for model in (:full, :reduced), loss in (true, false)
        m = Capillary.MarcatiliMode(125e-6, core; model, loss)
        ω = PhysData.wlfreq(800e-9)
        @test Modes.dispersion(m, 2, ω; z=0.5) ≈ direct(m, 0.5, 800e-9) rtol=1e-5
    end
end

@testset "On-axis intensity statistics" begin
    # Manually normalise the field distribution of HE11 to find scaling factor between
    # power and intensity
    a = 13e-6
    unm = besselj_zero(0, 1)
    E(r) = besselj(0, unm*r/a)
    area, err = hquadrature(0, a; rtol=1e-10) do r
        2π*r * abs2(E(r))
    end

    # For J₀(unm)=0 the disk integral is πa²J₁(unm)².
    @test area ≈ π*a^2*besselj(1, unm)^2 rtol=1e-10
    @test 0 <= err <= 1e-10 * area

    energy = 1e-6
    gas = :Ar
    pres = 5
    τ = 30e-15
    λ0 = 800e-9
    grid = Grid.RealGrid(15e-2, 800e-9, (160e-9, 3000e-9), 1e-12)
    m = Capillary.MarcatiliMode(a, gas, pres, loss=false)
    aeff(z) = Modes.Aeff(m, z=z)

    dens0 = PhysData.density(gas, pres)
    densityfun(z) = dens0
    responses = (Nonlinear.Kerr_field(PhysData.γ3_gas(gas)),)
    linop, βfun!, _, _ = LinearOps.make_const_linop(grid, m, λ0)
    inputs = Fields.GaussField(λ0=λ0, τfwhm=τ, energy=energy)
    Eω, transform, FT = Amalthea.setup(
        grid, densityfun, responses, inputs, βfun!, aeff)

    statsfun = Stats.default(grid, Eω, m, linop, transform; gas=gas, onaxis=true)
    output = Output.MemoryOutput(0, grid.zmax, 201, statsfun)
    Amalthea.run(Eω, grid, linop, transform, FT, output, status_period=5)

    power = output["stats"]["peakpower"]
    intensity = output["stats"]["peakintensity"]
    @test length(power) == length(intensity) > 1
    @test all(x -> isfinite(x) && x > 0, power)
    @test all(isapprox.(intensity, power/area; rtol=1e-8))
end

end
