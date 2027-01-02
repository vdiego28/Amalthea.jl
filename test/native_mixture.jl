include("native_comparison.jl")
import Hankel

# Return the geometry once, so response controls cannot also change
# dispersion, the beam, the projection or the nonlinear normalisation.
function mixture_geometry(kind, gases, pressures)
    λ0 = 800e-9
    if kind === :average
        grid = Grid.RealGrid(0.15, λ0, (160e-9, 3000e-9), 1e-12)
        pulse = Fields.GaussField(; λ0, τfwhm=30e-15, energy=1e-6)
        mode = Capillary.MarcatiliMode(125e-6, gases, pressures; loss=false)
        linop, βfun!, _, _ = LinearOps.make_const_linop(grid, mode, λ0)
        setup = (density, resp) -> Amalthea.setup(grid, density, resp, pulse, βfun!,
                                                  z -> Modes.Aeff(mode; z))
        return (; grid, linop, setup, dt=0.01, expected=NonlinearRHS.TransModeAvg)
    elseif kind === :modal
        grid = Grid.RealGrid(0.1, λ0, (400e-9, 2000e-9), 0.5e-12)
        pulse = Fields.GaussField(; λ0, τfwhm=20e-15, energy=5e-6)
        modes = (Capillary.MarcatiliMode(125e-6, gases, pressures),)
        linop = LinearOps.make_const_linop(grid, modes, λ0)
        setup = (density, resp) -> Amalthea.setup(grid, density, resp, pulse, modes, :y)
        return (; grid, linop, setup, dt=0.001, expected=NonlinearRHS.TransModal)
    end
    radial = kind === :radial
    @test radial || kind === :free
    grid = Grid.RealGrid(radial ? 0.05 : 0.01, λ0, (400e-9, 2000e-9), radial ? 0.2e-12 : 0.5e-12)
    space = radial ? Hankel.QDHT(1e-3, 32, dim=2) : Grid.FreeGrid(240e-6, 16, 210e-6, 14)
    index = PhysData.ref_index_fun(gases, pressures)
    linop = LinearOps.make_const_linop(grid, space, index)
    normalise = radial ? NonlinearRHS.const_norm_radial(grid, space, index) :
                         NonlinearRHS.const_norm_free(grid, space, index)
    beam = Fields.GaussGaussField(; λ0, τfwhm=20e-15, energy=radial ? 1e-7 : 2e-7,
                                   w0=radial ? 150e-6 : 80e-6, propz=radial ? -0.025 : 0.0)
    setup = (density, resp) -> Amalthea.setup(grid, space, density, normalise, resp, beam)
    expected = radial ? NonlinearRHS.TransRadial : NonlinearRHS.TransFree
    return (; grid, linop, setup, dt=radial ? 0.001 : 0.0005, expected)
end

function mixture_input(geometry, density, responses)
    input, rhs, _ = with_logger(NullLogger()) do
        geometry.setup(z -> density, responses)
    end
    @test rhs isa geometry.expected
    @test !(rhs isa NonlinearRHS.TransModal) || !rhs.full
    return input, rhs
end

function check_mixture(kind)
    with_backend_defaults() do
        pressure = kind === :average ? 5.0 : kind === :radial ? 1.2 : 1.0
        half = PhysData.pressure(:Ar, PhysData.density(:Ar, pressure)/2)
        @testset "$gases" for gases in ((:Ar, :Ar), (:Ar, :Kr))
            equal = gases[2] === :Ar
            pressures = (half, equal ? half : 0.6half)
            densities = collect(PhysData.density.(gases, pressures))
            γ = PhysData.γ3_gas.(gases)
            @test (densities[1] == densities[2]) == equal
            @test (γ[1] == γ[2]) == equal
            responses = map(c -> (Nonlinear.Kerr_field(c),), γ)
            geometry = mixture_geometry(kind, gases, pressures)
            (; grid, linop, dt) = geometry
            input, rhs = mixture_input(geometry, densities, responses)
            signal = [-1.25e9, 0.0, 2.5e9]
            observed = fill(NaN, 3)
            NonlinearRHS.Et_to_Pt!(observed, signal, rhs.resp, rhs.densityfun(0.0))
            factor = PhysData.ε_0 * sum(γ .* densities)
            @test observed ≈ factor .* signal.^3 rtol=1e-13
            @test iszero(observed[2])
            first_input, control = mixture_input(geometry, first(densities), first(responses))
            @test first_input == input
            result = compare_fixed(rhs, linop, input, grid.zmax, dt; control, adaptive_step=true,
                step_rtol=kind === :modal ? 1e-10 : 1e-13,
                retry=kind === :average ? dt/100 : nothing, controller_rtol=1e-11)

            if equal && kind in (:modal, :free)
                # Retain the physical half-fill check as a separate
                # comparison. Both the index and the response change.
                single = mixture_geometry(kind, :Ar, half)
                half_input, half_rhs = mixture_input(single, first(densities), first(responses))
                @test half_input == input
                ru = RK45.RustNativeStepper(half_rhs, single.linop, copy(input), 0.0, dt;
                                            min_dt=dt, max_dt=dt)
                try
                    @test RK45._native_backend(ru) === :cpu
                    @test relative_error(result.native, field_at!(ru, grid.zmax)) > 1e-3
                finally
                    finalize(ru._handle)
                end
            end
            if !equal
                # The ADK response holds several full-sized scratch arrays.
                # Its name belongs in the fallback reason, its buffers do not.
                ionpot = PhysData.ionisation_potential(gases[2])
                plasma = Nonlinear.PlasmaCumtrapz(grid.to, grid.to,
                                                   Ionisation.IonRateADK(ionpot), ionpot)
                @testset "$reason" for (reason, invalid) in (
                    ("shape mismatch", (responses[1],)),
                    ("single plain Kerr response", (responses[1], (responses[2]..., responses[2]...))),
                    ("species 2", (responses[1], (responses[2]..., plasma))),
                )
                    bad_input, bad_rhs = mixture_input(geometry, densities, invalid)
                    err = check_ineligible(reason) do
                        RK45.RustNativeStepper(bad_rhs, linop, bad_input, 0.0, dt)
                    end
                    name = kind === :average ? "mode-averaged" : kind === :free ? "free-space" : string(kind)
                    @test occursin(name, err.msg)
                    @test length(err.msg) < 320
                    if reason == "species 2"
                        @test occursin("species 2", err.msg)
                        @test occursin("Julia stepper", err.msg)
                        @test occursin("PlasmaCumtrapz", err.msg)
                    end
                end
            end
        end
    end
end
