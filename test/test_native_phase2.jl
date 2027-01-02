using TestItems

@testitem "Native-Rust Phase 2a (mode-avg Kerr, EnvGrid)" tags=[:rust] begin
    using Amalthea
    include("native_comparison.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        with_backend_defaults() do
            input, grid, linop, rhs, _, _ = with_logger(NullLogger()) do
                Interface.prop_capillary_args(125e-6, 0.15, :He, 1.0;
                    λ0=800e-9, λlims=(200e-9, 4e-6), trange=1e-12,
                    raman=false, plasma=false, kerr=true, shotnoise=false,
                    energy=1e-6, τfwhm=30e-15, envelope=true)
            end
            @test grid isa Grid.EnvGrid
            @test rhs isa NonlinearRHS.TransModeAvg
            @testset "Single-step equivalence (EnvGrid Kerr)" begin
                julia = RK45.PreconStepper(rhs, linop, copy(input), 0.0, 0.01)
                native = RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, 0.01)
                check_step!(julia, native)
                finalize(native._handle)
            end
            @testset "Fixed-step trajectory and linear control" begin
                options = (; min_dt=0.01, max_dt=0.01)
                julia = RK45.PreconStepper(rhs, linop, copy(input), 0.0, 0.01; options...)
                native = RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, 0.01; options...)
                result = check_solve!(julia, native, grid.zmax)
                check_effect(result.native, result.oracle, input .* exp.(linop .* grid.zmax), 1e-6)
                finalize(native._handle)
            end
        end
    end
end

@testitem "Native-Rust Phase 2b (plasma, RealGrid)" tags=[:rust] begin
    using Amalthea
    include("native_comparison.jl")

    function plasma_fixture(energy, plasma, native)
        withenv("AMALTHEA_USE_RUST_NATIVE" => native, "AMALTHEA_USE_RUST_IONISATION" => native) do
            input, grid, linop, rhs, _, _ = with_logger(NullLogger()) do
                Interface.prop_capillary_args(125e-6, 0.10, :He, 1.0;
                    λ0=800e-9, λlims=(150e-9, 4e-6), trange=500e-15,
                    raman=false, plasma, kerr=true, shotnoise=false, energy, τfwhm=30e-15)
            end
            @test grid isa Grid.RealGrid
            @test rhs isa NonlinearRHS.TransModeAvg
            terms = filter(r -> r isa Nonlinear.PlasmaCumtrapz, rhs.resp)
            if plasma === :PPT
                rate = only(terms).ratefunc
                @test rate isa Ionisation.IonRatePPTAccel
                @test isnothing(rate.rust_handle) == (native == "0")
            else
                @test isempty(terms)
            end
            return input, grid.zmax, linop, rhs
        end
    end

    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        # Near-zero ionisation exercises the low-field limit. At high
        # energy, dropping the plasma density factor must fail both the
        # Julia comparison and the separation from the Kerr-only control.
        @testset "$label" for (label, energy, dt) in (("Low-field PPT", 2e-6, 0.01),
                                                      ("Density-factor regression", 1.6e-3, 0.005))
            with_backend_defaults() do
                input, distance, linop, rhs = plasma_fixture(energy, :PPT, "1")
                reference, _, ref_linop, oracle = plasma_fixture(energy, :PPT, "0")
                @test reference == input
                @test ref_linop == linop
                @test !RK45._gpu_native_eligible(rhs, linop, length(input))
                if energy == 2e-6
                    jl = RK45.PreconStepper(oracle, linop, copy(input), 0.0, dt)
                    ru = RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, dt)
                    check_step!(jl, ru)
                    finalize(ru._handle)
                    opts = (; min_dt=dt, max_dt=dt)
                    jl = RK45.PreconStepper(oracle, linop, copy(input), 0.0, dt; opts...)
                    ru = RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, dt; opts...)
                    result = check_solve!(jl, ru, distance)
                    finalize(ru._handle)
                    # The LUT should be effectively inactive at this intensity.
                    _, _, _, kerr = plasma_fixture(energy, false, "0")
                    baseline = RK45.PreconStepper(kerr, linop, copy(input), 0.0, dt; opts...)
                    @test relative_error(result.oracle, field_at!(baseline, distance)) < 1e-10
                else
                    off, _, off_linop, kerr = plasma_fixture(energy, false, "0")
                    @test input == off && linop == off_linop
                    compare_fixed(rhs, linop, input, distance, dt; oracle_rhs=oracle,
                                  control=kerr, effect_floor=1e-4, rtol=1e-10)
                end
            end
        end
    end
end
