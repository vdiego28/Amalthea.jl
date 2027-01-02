using TestItems

@testitem "Interface polarisation and pulse power" tags=[:sim_interface] begin
using Amalthea
import Test: @test, @testset
import Logging

logger = Logging.SimpleLogger(stdout, Logging.Warn)
Logging.with_logger(logger) do

@testset "Polarisation" begin
    args = (100e-6, 0.1, :He, 1)
    kwargs = (λ0=800e-9, τfwhm=10e-15, energy=1e-12, trange=400e-15,
              λlims=(200e-9, 4e-6), shotnoise=false)
    @testset "linear, single mode" begin
        o1 = prop_capillary(args...; polarisation=0.0, kwargs...)
        o2 = prop_capillary(args...; polarisation=:linear, modes=1, kwargs...)
        @test o1["Eω"][:, 1, :] ≈ o2["Eω"][:, 1, :]
        @test size(o1["Eω"], 2) == 2*size(o2["Eω"], 2)
    end
    @testset "linear, multimode" begin
        o1 = prop_capillary(args...; polarisation=0.0, modes=4, kwargs...)
        o2 = prop_capillary(args...; polarisation=:linear, modes=4, kwargs...)
        @test o1["Eω"][:, 1:2:end, :] ≈ o2["Eω"][:, :, :]
    end
    @testset "x/y" begin
        o1 = prop_capillary(args...; polarisation=:x, modes=4, kwargs...)
        o2 = prop_capillary(args...; polarisation=:y, modes=4, kwargs...)
        @test o1["Eω"][:, 1:2:end, :] ≈ o2["Eω"][:, 2:2:end, :]
        @test all(iszero, o1["Eω"][:, 2:2:end, 1])
        @test isapprox(o1["stats"]["energy"][1, 1], kwargs.energy; rtol=1e-4)
        @test isapprox(o2["stats"]["energy"][2, 1], kwargs.energy; rtol=1e-4)
        @test all(iszero, o2["Eω"][:, 1:2:end, 1])
    end
    @testset "circular, $modes" for modes in (:HE11, :HE12, 1, 2)
        o1 = prop_capillary(args...; modes, polarisation=:circular, kwargs...)
        o2 = prop_capillary(args...; modes, polarisation=1.0, kwargs...)
        @test o1["Eω"] == o2["Eω"]
        input = Processing.energy(o1)[:, 1]
        @test length(input) == 2 * (modes isa Integer ? modes : 1)
        @test input[1:2] ≈ fill(kwargs.energy/2, 2)
        @test all(iszero, input[3:end])
        o3 = prop_capillary(args...; modes, polarisation=-1.0, kwargs...)
        @test o2["Eω"][:, 1:2:end, :] ≈ o3["Eω"][:, 1:2:end, :]
        @test o2["Eω"][:, 2:2:end, :] ≈ -o3["Eω"][:, 2:2:end, :]
    end
    @testset "elliptical, $modes" for modes in (:HE11, :HE12, 1, 2)
        ε = 0.5
        o1 = prop_capillary(args...; modes, polarisation=ε, kwargs...)
        input = Processing.energy(o1)[:, 1]
        @test length(input) == 2 * (modes isa Integer ? modes : 1)
        @test input[1:2] ≈ kwargs.energy .* [1, ε^2] ./ (1+ε^2)
        @test all(iszero, input[3:end])
        @test ε^2*sum(abs2.(o1["Eω"][:, 1:2:end, :])) ≈ sum(abs2.(o1["Eω"][:, 2:2:end, :]))
    end
end

##
@testset "Peak power vs energy" begin
    args = (100e-6, 0.1, :He, 1)
    kwargs = (λ0=800e-9, τfwhm=10e-15, shotnoise=false,
              trange=500e-15, λlims=(200e-9, 4e-6),
              saveN=51, plasma=false)
    shape_fac = ((:gauss, kwargs.τfwhm*sqrt(pi/log(16))),
                 (:sech, 2*kwargs.τfwhm/(2*log(1 + sqrt(2)))))
    function check_energy(op, oe, expected)
        energies = Processing.energy(op)
        @test energies ≈ Processing.energy(oe)
        @test sum(selectdim(energies, ndims(energies), 1)) ≈ expected rtol=1e-6
    end
    pp = 1e8
    @testset "$pol polarisation" for pol in (:linear, :circular)
        @testset "modes: $modes" for modes in (:HE11, :HE12, 1, 2)
            @testset "$(sf[1])" for sf in shape_fac
                s, f = sf
                op = prop_capillary(args...; pulseshape=s, power=pp, modes, polarisation=pol, kwargs...)
                oe = prop_capillary(args...; pulseshape=s, energy=f*pp, modes, polarisation=pol, kwargs...)
                check_energy(op, oe, f*pp)
                if s == :gauss
                    # stretch by factor of sqrt(2) with GDD
                    # peak power drops by 1/sqrt(2) but energy is the same
                    φ2 = kwargs.τfwhm^2/(4log(2))
                    op = prop_capillary(args...; pulseshape=s, power=pp/sqrt(2),
                                                modes, polarisation=pol, ϕ=[0, 0, φ2],
                                                kwargs...)
                    oe = prop_capillary(args...; pulseshape=s, energy=f*pp,
                                        modes, polarisation=pol, ϕ=[0, 0, φ2],
                                        kwargs...)
                    check_energy(op, oe, f*pp)
                end
            end
        end
    end
end

end # scoped logger
end

@testitem "Interface modal pulse inputs" tags=[:sim_interface] begin
using Amalthea
import Test: @test, @testset
import Logging

logger = Logging.SimpleLogger(stdout, Logging.Warn)
Logging.with_logger(logger) do

@testset "Input into higher-order modes" begin
    args = (100e-6, 0.1, :He, 1)
    kwargs = (λ0=800e-9, shotnoise=false, trange=250e-15, λlims=(200e-9, 4e-6),
              saveN=51, plasma=false)
    pkwargs = (τfwhm=10e-15, energy=1e-12, λ0=800e-9)
    # A supplied pulse owns its input parameters. A top-level propagator
    # must be ignored, even when its action would change the field.
    unexpected!(field, grid) = error("top-level propagator used with explicit pulse")
    @testset "mode average $m" for m in (:HE11, :HE12, :TE01, :TE02, :TM01)
        ip = Pulses.GaussPulse(;mode=m, pkwargs...)
        o = prop_capillary(args...; pulses=ip, modes=m, kwargs...,
                           propagator=m == :HE11 ? unexpected! : nothing)
        @test ndims(o["Eω"]) == 2
        @test Processing.energy(o)[1] ≈ pkwargs.energy
    end
    hybrid = (:HE21, :HE22, :HE23, :HE24)
    transverse = (:TE01, :TE02, :TE03, :TE04, :TM01, :TM02, :TM03, :TM04)
    families = ((4, (:HE11, :HE12, :HE13, :HE14), (:linear, :circular)),
                (hybrid, hybrid, (:linear, :circular)),
                (transverse, transverse, (:linear,)))
    for (modes, names, pols) in families, pol in pols
        components = pol == :linear ? 1 : 2
        @testset "modal $m $pol" for (idx, m) in enumerate(names)
            pulse = Pulses.GaussPulse(;mode=m, polarisation=pol, pkwargs...)
            out = prop_capillary(args...; pulses=pulse, modes, kwargs...,
                                 propagator=idx == 1 ? unexpected! : nothing)
            expected = zeros(components, length(names))
            expected[:, idx] .= pkwargs.energy/components
            @test Processing.energy(out)[:, 1] ≈ vec(expected)
        end
    end
end

@testset "multiple inputs" begin
    args = (100e-6, 0.1, :He, 1)
    kwargs = (λ0=800e-9, shotnoise=false, trange=250e-15, λlims=(200e-9, 4e-6),
              saveN=51, plasma=false)
    p1 = (λ0=800e-9, energy=1e-12, τfwhm=10e-15)
    p2 = (λ0=400e-9, energy=2e-12, τfwhm=30e-15)
    modes = (:HE11, :HE12, :HE13, :HE14)
    @testset "first pulse into $m1" for (idx1, m1) in enumerate(modes)
        ip1 = Pulses.GaussPulse(;mode=m1, p1...)
        @testset "second pulse into $m2" for (idx2, m2) in enumerate(modes)
            ip2 = Pulses.GaussPulse(;mode=m2, p2...)
            o = prop_capillary(args...; pulses=[ip1, ip2], modes=4, kwargs...)
            expected = zeros(length(modes))
            expected[idx1] += p1.energy
            expected[idx2] += p2.energy
            @test Processing.energy(o)[:, 1] ≈ expected
            if idx1 != idx2
                widths = Processing.fwhm_t(o)
                @test widths[idx1, 1] ≈ p1.τfwhm rtol=1e-3
                @test widths[idx2, 1] ≈ p2.τfwhm rtol=1e-3
            end
        end
    end
end

end # scoped logger
end

@testitem "Interface propagators and Gaussian beam pulses" tags=[:sim_interface] begin
using Amalthea
import Amalthea.Capillary: besselj, get_unm
import Amalthea.Modes: hquadrature
import Test: @test, @testset
import Logging

logger = Logging.SimpleLogger(stdout, Logging.Warn)
Logging.with_logger(logger) do

@testset "propagators" begin
    # passing ϕ keyword argument and an equivalent propagator function should yield
    # the same result.
    args = (100e-6, 0.1, :He, 1)
    kwargs = (λ0=800e-9, shotnoise=false, trange=250e-15, λlims=(200e-9, 4e-6),
              saveN=51, plasma=false)
    p = (λ0=800e-9, energy=1e-12, τfwhm=10e-15)
    ϕ = [0, 0, 10e-30, 100e-45]
    calls = Ref(0)
    function prop!(Eω, grid)
        calls[] += 1
        Fields.prop_taylor!(Eω, grid, ϕ, 800e-9)
    end
    @testset "explicit pulse = $explicit" for explicit in (true, false)
        function simulate(options)
            input = explicit ? (;pulses=Pulses.GaussPulse(;p..., options...)) :
                               (;p..., options...)
            prop_capillary(args...; kwargs..., input...)
        end
        calls[] = 0
        op = simulate((;propagator=prop!))
        ot = simulate((;ϕ))
        @test calls[] == 1
        @test op["Eω"][:, 1] ≈ ot["Eω"][:, 1]
        width = Processing.fwhm_t(op)[1]
        @test width > 1.01p.τfwhm
        @test width ≈ Processing.fwhm_t(ot)[1] rtol=1e-3
        @test Processing.energy(op)[1] ≈ p.energy
        @test Processing.energy(ot)[1] ≈ p.energy
    end
end

@testset "Propagated polarisation components" begin
    λ0, energy, τfwhm = 800e-9, 1e-12, 10e-15
    common = (; λ0, energy, ϕ=[0.23])
    ω = collect(range(1.0e15, 4.0e15; length=201))
    Iω = exp.(-((ω .- PhysData.wlfreq(λ0)) ./ 2e14).^2)
    shapes = (
        kw -> Pulses.GaussPulse(; common..., τfwhm, kw...),
        kw -> Pulses.SechPulse(; common..., τfwhm, kw...),
        kw -> Pulses.CustomPulse(; common..., Itshape=t -> exp(-(t/τfwhm)^4), kw...),
        kw -> Pulses.DataPulse(ω, Iω, zeros(length(ω)); common..., kw...),
    )
    function initial(pulse)
        field, grid = Interface.prop_capillary_args(100e-6, 0.1, :He, 1;
            λ0, λlims=(200e-9, 4e-6), trange=250e-15,
            pulses=pulse, shotnoise=false, plasma=false)
        return field, grid
    end
    for shape in shapes
        original, _ = initial(shape((; polarisation=:linear)))
        for polarisation in (:circular, 0.5, -0.5)
            calls = Ref(0)
            function amplify!(field, grid)
                calls[] += 1
                field .*= 2
            end
            field, grid = initial(shape((; polarisation, propagator=amplify!)))
            ε = polarisation === :circular ? 1.0 : polarisation
            @test calls[] == 2
            @test size(field) == (length(original), 2)
            @test field[:, 1] ≈ 2vec(original) / sqrt(1 + ε^2) rtol=1e-10
            # Real FFT endpoints cannot carry an imaginary phase. Compare
            # the entire spectrum to a separately phase-shifted linear pulse
            # and the signed quarter cycle at the occupied carrier bin.
            shifted, _ = initial(shape((; polarisation=:linear,
                                        ϕ=[common.ϕ[1] + sign(ε) * π/2])))
            @test field[:, 2] ≈ 2abs(ε) * vec(shifted) / sqrt(1 + ε^2) rtol=1e-10
            peak = argmax(abs2.(field[:, 1]))
            @test angle(field[peak, 2] / field[peak, 1]) ≈ -sign(ε) * π/2 atol=1e-12
            @test Processing.energy(grid, field) ≈ 4energy * [1, ε^2] / (1 + ε^2) rtol=1e-6
        end
    end
    @test common.ϕ == [0.23]
end

@testset "GaussBeamPulse" begin
    function overlap(n, m, kind, w0)
        unm = get_unm(n, m, kind)

        mode(ρ) = ρ >= 1 ? 0.0 : besselj(0, unm*ρ)
        beam(ρ) = exp(-ρ^2/w0^2)

        numerator, err = hquadrature(0, 1; rtol=1e-10) do ρ
            mode(ρ)*beam(ρ)*ρ
        end
        @test err < 1e-9 * abs(numerator)
        # Exact Bessel norm over the core and Gaussian norm over all space.
        den1 = besselj(1, unm)^2/2
        den2 = w0^2/4
        numerator/sqrt(den1*den2)
    end
    Nmodes = 16
    ovlp = overlap.(1, 1:Nmodes, :HE, 0.64)
    gauss_overlaps = abs2.(ovlp)


    a = 100e-6
    args = (a, 0.1, :He, 1)
    kwargs = (λ0=800e-9, shotnoise=false, trange=250e-15,
              λlims=(200e-9, 4e-6), saveN=51, plasma=false, loss=false)
    p = (λ0=800e-9, energy=1e-12, τfwhm=10e-15)
    gpl = Pulses.GaussPulse(;p...)
    gpc = Pulses.GaussPulse(;polarisation=:circular, p...)
    pulse = Pulses.GaussBeamPulse(0.64*a, gpl)
    Eω, grid, linop, transform, FT, o = Interface.prop_capillary_args(args...; pulses=pulse, modes=Nmodes, kwargs...)
    Amalthea.run(Eω, grid, linop, transform, FT, o)
    energies = Processing.energy(o)[:, 1]
    @testset "linear mode $m" for m in 1:Nmodes
        @test energies[m] ≈ p.energy * gauss_overlaps[m]
    end

    # testing internals of GaussBeamPulse separately
    # do we get the same overlap integrals?
    modes = transform.ts.ms
    k = 2π/kwargs[:λ0]
    gauss = Fields.normalised_gauss_beam(k, pulse.waist)
    ovlps = [Modes.overlap(mi, gauss) for mi in modes]
    @test all(ovlps .≈ ovlp)

    # circular polarisation
    pulse = Pulses.GaussBeamPulse(0.64*a, gpc)
    o = prop_capillary(args...; pulses=pulse, modes=Nmodes, kwargs...)
    energies = Processing.energy(o)[:, 1]
    @testset "circular mode $m" for m in 1:Nmodes
        @test energies[2m] ≈ p.energy * gauss_overlaps[m]/2
        @test energies[2m-1] ≈ p.energy * gauss_overlaps[m]/2
    end

    # two GaussBeamPulses
    pulse1 = Pulses.GaussBeamPulse(0.64*a, gpl)
    gpl2 = Pulses.GaussPulse(;ϕ=[0, 100e-15], p...)
    pulse2 = Pulses.GaussBeamPulse(0.64*a, gpl2)
    o = prop_capillary(args...; pulses=[pulse1, pulse2], modes=Nmodes, kwargs...)
    energies = Processing.energy(o)[:, 1]
    @testset "delayed pair mode $m" for m in 1:Nmodes
        @test energies[m] ≈ 2p.energy * gauss_overlaps[m]
    end
end

end # scoped logger
end

@testitem "Interface defaults" tags=[:sim_interface] begin
using Amalthea
import Test: @test, @testset
import Logging

logger = Logging.SimpleLogger(stdout, Logging.Warn)
Logging.with_logger(logger) do

@testset "Defaults" begin
    @testset "Envelope plasma requires a carrier-resolved field" begin
        for plasma in (true, :PPT, :ADK)
            @test_throws "Plasma response for envelope fields" prop_capillary(
                100e-6, 0.1, :He, 1; λ0=800e-9, τfwhm=10e-15, energy=1e-12,
                trange=250e-15, λlims=(200e-9, 4e-6), shotnoise=false,
                envelope=true, plasma)
        end
    end
    @testset "Envelope propagation: $env" for env in [false, true]
        @testset "Defaults for $gas" for gas in PhysData.gas
            args = (100e-6, 0.1, gas, 1)
            kwargs = (λ0=800e-9, energy=1e-12, τfwhm=10e-15, shotnoise=false, trange=250e-15,
                      λlims=(200e-9, 4e-6), saveN=51, envelope=env)
            if gas == :Air
                @test_throws "no default γ3 source for material: Air" prop_capillary(args...; kwargs...)
            else
                setup = Interface.prop_capillary_args(args...; kwargs...)
                grid, transform, out = setup[2], setup[4], setup[end]
                @test grid isa (env ? Grid.EnvGrid : Grid.RealGrid)
                raman = env ? Nonlinear.RamanPolarEnv : Nonlinear.RamanPolarField
                molecular = gas in (:N2, :H2, :D2, :N2O, :CH4, :SF6)
                @test count(r -> r isa raman, transform.resp) == Int(molecular)
                @test count(r -> r isa Nonlinear.PlasmaCumtrapz, transform.resp) == Int(!env)
                @test length(transform.resp) == 1 + molecular + !env
                Amalthea.run(setup...)
                @test out["z"] == collect(range(0, args[2]; length=kwargs.saveN))
                field = out["Eω"]
                @test size(field) == (length(grid.ω), kwargs.saveN)
                @test all(isfinite, field)
                @test Processing.energy(out)[1] ≈ kwargs.energy rtol=1e-6
                @test !isapprox(field[:, end], field[:, 1]; rtol=1e-4)
            end
        end
    end
end

end # scoped logger
end

@testitem "Interface LunaPulse" tags=[:sim_interface] begin
using Amalthea
import Test: @test, @testset, @test_throws
import Logging

logger = Logging.SimpleLogger(stdout, Logging.Warn)
Logging.with_logger(logger) do

@testset "LunaPulse" begin
    args = (100e-6, 0.1, :He, 1)
    kwargs = (λ0=800e-9, τfwhm=10e-15, trange=400e-15, λlims=(200e-9, 4e-6), shotnoise=false)
    # Change the short-wavelength limit to force regridding.
    stage2 = (;kwargs..., λlims=(150e-9, 4e-6))
    function transfer(pulses, modes)
        result = prop_capillary(args...; pulses, modes, stage2...)
        energy = Processing.energy(result)
        return ndims(energy) == 1 ? energy[1] : energy[:, 1]
    end

    @testset "mode average" begin
        first = prop_capillary(args...; energy=10e-9, modes=:HE11, kwargs...)
        previous = Processing.energy(first)[end]
        @test transfer(Pulses.LunaPulse(first), :HE11) ≈ previous
        @test transfer(Pulses.LunaPulse(first; energy=5e-9), :HE11) ≈ 5e-9
        @test transfer(Pulses.LunaPulse(first; scale_energy=0.5), :HE11) ≈ 0.5previous
    end

    # Give every mode a different energy. A discarded or permuted mode is visible.
    inputs = [Pulses.GaussPulse(;λ0=kwargs.λ0, τfwhm=kwargs.τfwhm,
              energy=i*1e-9, mode=Symbol("HE1$i")) for i in 1:4]
    first = prop_capillary(args...; pulses=inputs, modes=4, kwargs...)
    previous = Processing.energy(first)[:, end]
    @test all(>(0), previous) && allunique(previous)
    pulse = Pulses.LunaPulse(first)
    @testset "rescaling" begin
        weights = [1, 0.75, 0.5, 0.25]
        @test transfer(pulse, 4) ≈ previous
        @test transfer(Pulses.LunaPulse(first; energy=5e-9), 4) ≈ 5e-9 .* previous ./ sum(previous)
        @test transfer(Pulses.LunaPulse(first; scale_energy=0.5), 4) ≈ 0.5previous
        @test transfer(Pulses.LunaPulse(first; scale_energy=weights), 4) ≈ weights .* previous
    end
    @testset "mode matching" begin
        @test_throws "not found in mode list" transfer(pulse, 2)
        @test_throws "not found in mode list" transfer(pulse, (:HE21, :HE22, :HE23, :HE24))
        expanded = transfer(pulse, 6)
        @test expanded[1:4] ≈ previous
        @test all(iszero, expanded[5:6])
    end
    @testset "additional inputs" begin
        extra = Pulses.GaussPulse(;λ0=400e-9, τfwhm=30e-15, energy=1e-9)
        @test transfer([pulse, extra], 4) ≈ previous .+ [1e-9, 0, 0, 0]
        beam = Pulses.GaussBeamPulse(0.64args[1], extra)
        # A finite mode list captures less than the incident beam energy.
        coupled = transfer(beam, 8)
        @test 0.98e-9 < sum(coupled) < 1e-9
        @test all(>(0), coupled)
        @test transfer([pulse, beam], 8) ≈ [previous; zeros(4)] .+ coupled
        second = prop_capillary(args...; kwargs..., λ0=400e-9, modes=4, energy=10e-9)
        combined = transfer([pulse, Pulses.LunaPulse(second)], 8)
        @test combined[1:4] ≈ previous .+ Processing.energy(second)[:, end]
        @test all(iszero, combined[5:8])
    end
end

end # scoped logger
end

@testitem "Interface temperature" tags=[:sim_interface] begin
using Amalthea
import Test: @test, @testset
import Logging

logger = Logging.SimpleLogger(stdout, Logging.Warn)
Logging.with_logger(logger) do

@testset "Temperature" begin
    common = (λ0=800e-9, τfwhm=10e-15, energy=1e-12, trange=400e-15,
              λlims=(200e-9, 4e-6), shotnoise=false)
    molecular = (;common..., kerr=false, plasma=false)
    @testset "$gas temperature" for (gas, options) in ((:He, common), (:H2, molecular))
        field(T) = prop_capillary(100e-6, 0.1, gas, 1; temperature=T, options...)["Eω"]
        first = field(300)
        @test first == field(300)
        warmer = field(400)
        @test first[:, 1] ≈ warmer[:, 1]
        @test !isapprox(first[:, end], warmer[:, end]; rtol=1e-5)
    end
    # The linear operator and density both change with temperature. Hold
    # the field and density fixed here to isolate the Raman response.
    args = (100e-6, 0.1, :H2, 1)
    kwargs = molecular
    Eω, _, _, t300, _, _ = Interface.prop_capillary_args(args...; temperature=300, kwargs...)
    _, _, _, t400, _, _ = Interface.prop_capillary_args(args...; temperature=400, kwargs...)
    Raman300 = t300.resp[1]
    Raman400 = t400.resp[1]
    NonlinearRHS.to_time!(t300.Eto, Eω, t300.Eωo, inv(t300.FT))
    ρ = t300.densityfun(0) # note: using same density to compare only NL response
    Pto300 = zero(t300.Eto)
    Pto300_2 = zero(t300.Eto)
    Pto400 = zero(t300.Eto)
    Raman300(Pto300, t300.Eto, ρ)
    Raman300(Pto300_2, t300.Eto, ρ)
    Raman400(Pto400, t300.Eto, ρ)
    @test all(isfinite, Pto300) && all(isfinite, Pto400)
    @test !isapprox(Pto300, Pto400; rtol=1e-4)
    @test Pto300 == Pto300_2
end

end # scoped logger
end

@testitem "Interface non-Marcatili modes" tags=[:sim_interface] begin
using Amalthea
include("backend_controls.jl")
import Test: @test, @testset, @test_throws
import Logging

logger = Logging.SimpleLogger(stdout, Logging.Warn)
Logging.with_logger(logger) do

@testset "Non-Marcatili modes via prop_capillary/prop_stepindex" begin
    # Bare modes take the mode-averaged path and have no modal axis.
    has_native = isfile(RK45._LIBAMALTHEA_RK45)
    if !has_native
        @test_skip "Resident dispatch requires the checkout library"
    end
    function check_propagation(simulate, saveN)
        expected = has_native ? RK45.RustNativeStepper : RK45.PreconStepper
        output = observed_solve(expected; native="1", legacy="0") do
            withenv(simulate, "AMALTHEA_NATIVE_GPU" => "off")
        end
        field = output["Eω"]
        @test size(field) == (length(output["grid"]["ω"]), saveN)
        @test all(isfinite, field)
        @test !isapprox(field[:, 1], field[:, end]; rtol=1e-5)
        return output
    end
    a = 15e-6
    gas = :Ar
    pres = 1.0
    w = 700e-9
    flength = 0.01
    λ0 = 800e-9
    kwargs = (λ0=λ0, τfwhm=20e-15, energy=1e-7, trange=1e-12,
              λlims=(200e-9, 3000e-9), raman=false, plasma=false, saveN=2,
              shotnoise=false)

    @testset "ZeisbergerMode" begin
        m = Antiresonant.ZeisbergerMode(a, gas, pres; wallthickness=w, loss=false)
        result = check_propagation(kwargs.saveN) do
            prop_capillary(a, flength, gas, pres; modes=m, kwargs...)
        end
        # Even in the finite window the pulse should retain at least 99% of
        # its energy. The default lossy HE11 mode loses more than half.
        @test maximum(abs, result["stats"]["energy"] ./ kwargs.energy .- 1) < 1e-2
    end

    @testset "VincettiMode" begin
        # Prebuilt modes carry their own gas fill. Six tubes of radius
        # 10 μm leave a 5 μm gap around this 15 μm core.
        tubes = (wallthickness=w, tube_radius=10e-6, Ntubes=6, loss=false)
        mv = Antiresonant.VincettiMode(a, gas, pres; tubes...)
        @test Antiresonant.getδ(mv.m.a, mv.r_ext, mv.Ntubes) ≈ 5e-6
        vacuum = Antiresonant.VincettiMode(a; tubes...)
        ω = PhysData.wlfreq(λ0)
        Δgas = real(PhysData.ref_index(gas, λ0, pres)) - 1
        Δmode = real(Modes.neff(mv, ω) - Modes.neff(vacuum, ω))
        # The relative increase is positive and smaller than (u₁₁ / (ka))².
        @test 0 < Δgas < Δmode < 1.001Δgas

        result = check_propagation(kwargs.saveN) do
            prop_capillary(a, flength, gas, pres; modes=mv, kwargs...)
        end
        @test maximum(abs, result["stats"]["energy"] ./ kwargs.energy .- 1) < 1e-6
    end

    @testset "single prebuilt mode + vector-field-required error" begin
        m = Antiresonant.ZeisbergerMode(a, gas, pres; wallthickness=w, loss=false)
        @test_throws "A vector field is required" prop_capillary(a, flength, gas, pres;
            modes=m, polarisation=:circular, kwargs...)
    end

    @testset "StepIndexMode via prop_stepindex" begin
        a2 = 5e-6
        # accellims matters for more than speed here: without it, `neff` does
        # a fresh `Roots.find_zeros` root-search on every call (no closed
        # form) — slow enough, when queried repeatedly (e.g. by Stats.default's
        # dispersion-curve computation), to look like a hang. Always pass it
        # for a StepIndexMode used in a real propagation, matching every
        # existing low-level example.
        stepindex_saveN = 2
        check_propagation(stepindex_saveN) do
            prop_stepindex(a2, 0.01, :SiO2, :Air;
                λ0=1030e-9, τfwhm=1e-12, energy=1e-9, trange=10e-12,
                λlims=(980e-9, 1200e-9), envelope=true, raman=true, saveN=stepindex_saveN,
                shotnoise=false, accellims=(900e-9, 1200e-9, 100))
        end
    end
end

end # scoped logger
end
