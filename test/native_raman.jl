# The molecular reference must use FFT convolution. A live legacy
# handle here would compare two copies of the same ADE implementation.
include("native_modal.jl")
import Hankel

function check_interface_raman()
    with_backend_defaults() do
        setup(raman) = with_logger(NullLogger()) do
            Interface.prop_capillary_args(125e-6, 0.05, :N2, 1.0;
                λ0=800e-9, λlims=(200e-9, 4e-6), trange=1e-12, raman,
                rotation=false, vibration=true, plasma=false, kerr=true,
                shotnoise=false, energy=1e-6, τfwhm=30e-15)
        end
        input, grid, linop, rhs, _, _ = setup(true)
        clean, _, linear, off, _, _ = setup(false)
        @test grid isa Grid.RealGrid
        @test input == clean && linop == linear
        polar = only(r for r in rhs.resp if r isa Nonlinear.RamanPolarField)
        @test polar.thg && isnothing(polar.rust_handle)
        @test length(Raman.flatten_sdo_oscillators(polar.r)) == 1
        active, inactive = similar(input), similar(input)
        rhs(active, input, 0.0)
        off(inactive, input, 0.0)
        @test relative_error(active, inactive) > 1e-3

        @testset "Resolved step at 1 mm" begin
            jl = RK45.PreconStepper(rhs, linop, copy(input), 0.0, 0.001)
            ru = RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, 0.001)
            control = RK45.PreconStepper(off, linop, copy(input), 0.0, 0.001)
            try
                check_step!(jl, ru; rtol=1e-8)
                @test RK45.step!(control)
                check_effect(ru.yn, jl.yn, control.yn, 1e-6)
            finally
                finalize(ru._handle)
            end
        end
        # Both solvers reject the original 1 cm trial. Retry at 10 nm,
        # where the ADE/FFT difference is below the 1e-13 step tier.
        compare_fixed(rhs, linop, input, grid.zmax, 0.01; control=off,
            adaptive_step=true, retry=1e-8, controller_rtol=1e-4, effect_floor=1e-5)
    end
end

function molecular_fixture(grid_type, geometry; gas=:N2, rotation=false, thg=true, δt=nothing)
    radial = geometry === :radial
    spatial = radial || geometry === :free
    pressure = spatial ? 1.5 : 1.0
    density = PhysData.density(gas, pressure)
    envelope = grid_type === Grid.EnvGrid
    λ0 = 800e-9
    options = isnothing(δt) ? (;) : (; δt)
    grid = grid_type(spatial ? 0.02 : 0.05, λ0,
                     (spatial ? 150e-9 : 400e-9, 2000e-9), 0.5e-12; options...)
    γ3 = PhysData.γ3_gas(gas)
    kerr = envelope ? Nonlinear.Kerr_env(γ3) : Nonlinear.Kerr_field(γ3)
    rr = Raman.raman_response(grid.to, gas; rotation, vibration=!rotation)
    @test length(Raman.flatten_sdo_oscillators(rr)) == (rotation ? 49 : 1)
    if rotation
        @test only(rr.Rs) isa Raman.RamanRespRotationalNonRigid
    end
    if spatial
        space = radial ? Hankel.QDHT(1.5e-3, 32, dim=2) : Grid.FreeGrid(440e-6, 16, 400e-6, 14)
        index = PhysData.ref_index_fun(gas, pressure)
        linop = LinearOps.make_const_linop(grid, space, index)
        normalise = radial ? NonlinearRHS.const_norm_radial(grid, space, index) :
                             NonlinearRHS.const_norm_free(grid, space, index)
        beam = Fields.GaussGaussField(; λ0, τfwhm=15e-15, energy=envelope ? 3e-5 : 6e-5,
                                      w0=150e-6, propz=-0.1)
        setup = resp -> Amalthea.setup(grid, space, z -> density, normalise, resp, beam)
        expected = radial ? NonlinearRHS.TransRadial : NonlinearRHS.TransFree
    else
        @test geometry === :average
        mode = capillary_mode(; gas)
        linop, βfun!, _, _ = LinearOps.make_const_linop(grid, mode, λ0)
        pulse = Fields.GaussField(; λ0, τfwhm=20e-15, energy=5e-6)
        setup = resp -> Amalthea.setup(grid, z -> density, resp, pulse, βfun!,
                                      z -> Modes.Aeff(mode; z))
        expected = NonlinearRHS.TransModeAvg
    end
    function build(response, harmonic=thg)
        responses = if isnothing(response)
            (kerr,)
        else
            polar = envelope ? Nonlinear.RamanPolarEnv(grid.to, response) :
                               Nonlinear.RamanPolarField(grid.to, response; thg=harmonic)
            @test isnothing(polar.rust_handle)
            (kerr, polar)
        end
        field, transform, _ = with_logger(NullLogger()) do
            setup(responses)
        end
        @test transform isa expected
        return field, transform
    end
    input, rhs = build(rr)
    clean, off = build(nothing)
    @test clean == input
    return (; input, grid, rhs, linop, density, rr, off, build, dt=spatial ? 0.0005 : 0.01)
end

function check_spatial_raman(grid_type, geometry)
    with_backend_defaults() do
        (; rhs, linop, input, dt, grid, off) = molecular_fixture(grid_type, geometry)
        if geometry == :radial
            profile_step((; rhs, linop, input, grid), dt, 1e-7)
            compare_threads(rhs, linop, input, grid.zmax, dt; control=off, rtol=1e-6)
        else
            compare_fixed(rhs, linop, input, grid.zmax, dt;
                          adaptive_step=true, step_rtol=1e-7, control=off)
        end
        if geometry == :radial && grid_type === Grid.RealGrid
            @testset "Rotational lines without THG" begin
                rotated = molecular_fixture(grid_type, geometry; rotation=true, thg=false)
                profile_step(rotated, dt, 2e-7)
                # A short comparison isolates the 49-line term from Kerr.
                compare_fixed(rotated.rhs, linop, input, 4dt, dt;
                              control=rotated.off, step_rtol=2e-7)
            end
        end
    end
end

function check_raman_harmonics()
    with_backend_defaults() do
        @testset "$geometry" for geometry in (:average, :radial, :modal, :free)
            # Keep the instantaneous Kerr response unchanged, varying
            # only the field squared in the Raman convolution.
            if geometry === :modal
                modes = (capillary_mode(gas=:N2),)
                build(thg) = modal_fixture(modes; gas=:N2, raman=:field, thg)
                case, control = build(false), build(true)
                @test case.input == control.input && case.linop == control.linop
                harmonic = control.rhs
            else
                case = molecular_fixture(Grid.RealGrid, geometry; thg=false)
                same, harmonic = case.build(case.rr, true)
                @test same == case.input
            end
            (; input, grid, rhs, linop, dt) = case
            @test !rhs.resp[2].thg && harmonic.resp[2].thg
            compare_fixed(rhs, linop, input, grid.zmax, dt; control=harmonic,
                          step_rtol=2e-7, rtol=geometry === :modal ? 1.5e-6 : 1e-6)
        end
    end
end

function check_molecular_response()
    with_backend_defaults() do
        @testset "$label" for (label, grid_type, gas, rotation, bound) in (
            ("Envelope vibration", Grid.EnvGrid, :N2, false, 1e-12),
            ("Carrier rotation", Grid.RealGrid, :N2, true, 1e-6),
            ("Density-dependent dephasing", Grid.RealGrid, :H2, false, 2e-5),
        )
            case = molecular_fixture(grid_type, :average; gas, rotation)
            (; rhs, linop, input, grid, dt, off) = case
            result = compare_fixed(rhs, linop, input, grid.zmax, dt; control=off,
                                   rtol=bound, step_rtol=grid_type === Grid.EnvGrid ? 1e-13 : bound/4,
                                   effect_floor=grid_type === Grid.EnvGrid ? 1e-5 : bound)
            if grid_type === Grid.EnvGrid
                @testset "Resolve the vibrational response in time" begin
                    # Change the convolution spacing only. The second
                    # half of the centred fine grid starts at zero.
                    spacing = grid.to[length(grid.to) ÷ 2 + 2]
                    fine = molecular_fixture(grid_type, :average; gas, rotation, δt=spacing/8)
                    @test length(fine.grid.to) == 8 * length(grid.to)
                    # Cropping at the Nyquist boundary can pad the FFT.
                    # Compare both halves in physical (Eω / N) units.
                    half, n = length(input) ÷ 2, length(fine.input)
                    bins = [1:half; n-half+1:n]
                    @test fine.grid.ω[bins] ≈ grid.ω rtol=1e-13
                    @test fine.input[bins] / n ≈ input / length(input) rtol=1e-13
                    @test norm(fine.input) / n ≈ norm(input) / length(input) rtol=1e-13
                    resolved = compare_fixed(fine.rhs, fine.linop, fine.input, grid.zmax, dt;
                                             control=fine.off, step_rtol=1e-13, rtol=bound,
                                             effect_floor=1e-5)
                    # The sampled response itself remains resolution dependent.
                    @test relative_error(resolved.oracle[bins] / n,
                                         result.oracle / length(input)) > 1e-6
                end
            elseif gas === :H2
                oscillator = only(case.rr.Rs)
                τ = oscillator.τ2ρ
                @test 0 < τ(case.density) < Inf
                @test !isapprox(τ(case.density), τ(2case.density); rtol=1e-6)
                # Recreate the historical placeholder density while keeping
                # the actual gas pressure and response amplitude fixed.
                wrong = Raman.RamanRespSingleDampedOscillator(
                    oscillator.K, oscillator.Ω, ρ -> τ(1.0))
                original, placeholder = case.build(Raman.CombinedRamanResponse(grid.to, [wrong]))
                @test original == input
                check_effect(result.native, result.oracle,
                             profile_reference(case, dt; rhs=placeholder), bound)
            end
        end
    end
end
