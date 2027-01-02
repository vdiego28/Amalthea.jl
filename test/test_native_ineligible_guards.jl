using TestItems

@testitem "Native-Rust Phase I item 7 (NativeIneligible guard regressions)" tags=[:rust] begin
    import Test: @test, @test_skip, @testset
    using Amalthea
    using Amalthea.RK45: RustNativeStepper
    import LinearAlgebra: norm
    include("backend_controls.jl")
    import Amalthea: Grid, NonlinearRHS, Fields, LinearOps, PhysData, Nonlinear, Ionisation
    import Hankel

    libpath = RK45._LIBAMALTHEA_RK45
    if !isfile(libpath)
        @test_skip "Rust library not found"
    else
        @testset "Unrecognized bare f! closure is rejected, not silently zero-nonlinearity" begin
            # Phase 8's own postmortem (docs/dev/native-port/PORT_LOG.md): before this
            # guard existed, a raw ad-hoc closure (as RK45.jl's own low-level
            # unit tests use to exercise the Julia solver plumbing directly)
            # silently ran with zero nonlinearity under the native path,
            # since none of the `native_set_*_params` calls recognize it.
            bogus_f! = (nl, Eω, z) -> (nl .= Eω)
            linop = zeros(ComplexF64, 8)
            y0 = ones(ComplexF64, 8)
            check_ineligible("f! is not one of") do
                RustNativeStepper(bogus_f!, linop, y0, 0.0, 0.01)
            end
            final = observed_solve(RK45.PreconStepper) do
                _, y, _ = RK45.solve_precon(bogus_f!, linop, y0, 0.0, 0.01, 0.1;
                                              output=true, outputN=2)
                y[:, end]
            end
            @test final ≈ y0 .* exp(0.1) rtol=1e-7
        end

        @testset "Non-finite flength with a z-dependent linop is rejected" begin
            # A z-dependent linop (Marcatili graded-core capillary) needs a
            # finite `flength` to build the resident z-LUTs at construction
            # time — `RustNativeStepper`'s default `flength=Inf` must not
            # silently proceed as if the linop were constant.
            radius = 125e-6
            flength = 0.5
            gas = :Ar
            pressure = (0.5, 5.0)  # a real two-point pressure gradient
            λ0 = 800e-9
            λlims = (200e-9, 4e-6)
            trange = 1e-12
            kw = (; λ0, λlims, trange, raman=false, plasma=false, kerr=true,
                    shotnoise=false, energy=1e-6, τfwhm=30e-15)

            Eω, grid, linop, transform, FT, output = with_logger(NullLogger()) do
                Interface.prop_capillary_args(radius, flength, gas, pressure; kw...)
            end
            @test linop isa Amalthea.Capillary.ZDepLinopMarcatili

            # Deliberately omit `flength` (defaults to `Inf`) — must throw,
            # not silently build a bogus resident linop-LUT.
            check_ineligible("finite `flength`") do
                RustNativeStepper(transform, linop, copy(Eω), 0.0, 0.001)
            end
            check_ineligible("finite `flength`") do
                RustNativeStepper(transform, linop, copy(Eω), 0.0, 0.001; flength=NaN)
            end

            # Sanity check the guard's other side: passing the real, finite
            # `flength` must succeed (confirms this is a targeted rejection
            # of non-finite `flength`, not the z-dependent linop itself).
            s = RustNativeStepper(transform, linop, copy(Eω), 0.0, 0.001; flength=flength)
            @test RK45._native_backend(s) === :cpu
            finalize(s._handle)
            @test s._handle.ptr == C_NULL
        end

        @testset "Gradient responses use local density" begin
            function trajectory(gas, pressure, native, response)
                expected = native && !response ? RustNativeStepper : RK45.PreconStepper
                observed_solve(expected; native=native ? "1" : "0") do
                    E, grid, L, rhs!, _, _ = Interface.prop_capillary_args(
                        125e-6, 0.002, gas, pressure; λ0=800e-9, λlims=(150e-9, 4e-6),
                        trange=500e-15, τfwhm=30e-15, energy=gas == :He ? 1.6e-3 : 1e-4,
                        plasma=response && gas == :He ? :ADK : false,
                        raman=response && gas == :N2, shotnoise=false)
                    dt = grid.zmax / 20
                    @test L isa Amalthea.Capillary.ZDepLinopMarcatili
                    if native && response
                        check_ineligible("pressure gradients with plasma or Raman") do
                            RustNativeStepper(rhs!, L, copy(E), 0.0, dt; flength=grid.zmax)
                        end
                    end
                    z, y, _ = RK45.solve_precon(rhs!, L, E, 0.0, dt, grid.zmax;
                        min_dt=dt, max_dt=dt, output=true, outputN=21, status_period=Inf)
                    @test z == collect(range(0, grid.zmax; length=21))
                    @test y[:, 1] == E
                    y
                end
            end

            with_logger(NullLogger()) do
                @testset "$gas" for (gas, pressure) in ((:He, (1.0, 4.0)),
                                        (:N2, ([0.0, 0.001, 0.002], [1.0, 2.0, 4.0])))
                    oracle = trajectory(gas, pressure, false, true)
                    actual = trajectory(gas, pressure, true, true)
                    control = trajectory(gas, pressure, false, false)
                    kerr = trajectory(gas, pressure, true, false)
                    first_step = norm(actual[:, 2] - oracle[:, 2]) / norm(oracle[:, 2])
                    error = norm(actual - oracle) / norm(oracle)
                    effect = norm(control - oracle) / norm(oracle)
                    println("Gradient $gas first step=$first_step trajectory=$error effect=$effect")
                    @test first_step < 1e-13
                    @test error < 1e-6
                    @test effect > 1e-5
                    @test norm(kerr - control) / norm(control) < 1e-6
                end
            end
        end

        @testset "Missing Rust ionisation handle is rejected, not silently ignored" begin
            # A plasma response whose `ratefunc` was never built with a Rust
            # handle (AMALTHEA_USE_RUST_IONISATION unset/disabled at construction
            # time) must not silently propagate with plasma switched off —
            # that would be the same class of silent-wrong-physics bug as the
            # Phase I preamble's missing-density-factor finding, just for a
            # totally-absent contribution instead of a partially-wrong one.
            gas = :Ar; pres = 1.5; τ = 15e-15; λ0 = 800e-9
            w0 = 150e-6; energy = 6e-5; L = 0.02
            grid = Grid.RealGrid(L, λ0, (150e-9, 2000e-9), 0.5e-12)
            q    = Hankel.QDHT(4e-3, 32, dim=2)
            dens0 = PhysData.density(gas, pres)
            densityfun(z) = dens0
            ionpot = PhysData.ionisation_potential(gas)
            # `_make_rust_ionization_handle` (Ionisation.jl) builds a Rust
            # handle whenever the library is present and EITHER
            # `AMALTHEA_USE_RUST_IONISATION=1` OR the native stepper is enabled
            # (`AMALTHEA_USE_RUST_NATIVE`, on by default since Phase 8) — so
            # `ionrate.rust_handle` is only genuinely `nothing` when BOTH are
            # explicitly turned off at construction time.
            ionrate = withenv("AMALTHEA_USE_RUST_IONISATION" => "0",
                               "AMALTHEA_USE_RUST_NATIVE" => "0") do
                Ionisation.IonRatePPTCached(gas, λ0)
            end
            plasma_resp = Nonlinear.PlasmaCumtrapz(grid.to, grid.to, ionrate, ionpot)
            responses = (Nonlinear.Kerr_field(PhysData.γ3_gas(gas)), plasma_resp)
            linop   = LinearOps.make_const_linop(grid, q, PhysData.ref_index_fun(gas, pres))
            normfun = NonlinearRHS.const_norm_radial(grid, q, PhysData.ref_index_fun(gas, pres))
            inputs  = Fields.GaussGaussField(λ0=λ0, τfwhm=τ, energy=energy, w0=w0, propz=-0.1)

            Eω, transform, FT = with_logger(NullLogger()) do
                Amalthea.setup(grid, q, densityfun, normfun, responses, inputs)
            end

            @test isnothing(ionrate.rust_handle)
            check_ineligible("no Rust ionisation handle") do
                RustNativeStepper(transform, linop, copy(Eω), 0.0, 0.0005)
            end
        end
    end
end
