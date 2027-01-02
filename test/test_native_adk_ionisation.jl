using TestItems

@testitem "Native-Rust Phase I item 3 (ADK ionisation, RealGrid)" tags=[:rust] begin
    using Amalthea
    include("native_comparison.jl")

    function adk_fixture(plasma, native)
        withenv("AMALTHEA_USE_RUST_NATIVE" => native, "AMALTHEA_USE_RUST_IONISATION" => "0") do
            input, grid, linop, rhs, _, _ = with_logger(NullLogger()) do
                # Above the ADK threshold, with a resolvable density effect.
                Interface.prop_capillary_args(125e-6, 0.1, :He, 1.0; λ0=800e-9,
                    λlims=(150e-9, 4e-6), trange=500e-15, raman=false, plasma,
                    kerr=true, shotnoise=false, energy=1.6e-3, τfwhm=30e-15)
            end
            @test grid isa Grid.RealGrid
            if plasma === :ADK
                rate = only(r.ratefunc for r in rhs.resp if r isa Nonlinear.PlasmaCumtrapz)
                @test rate isa Ionisation.IonRateADK
                @test rate.threshold
                @test isnothing(rate.rust_handle) == (native == "0")
            end
            return input, linop, rhs
        end
    end

    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        with_backend_defaults() do
            input, linop, rhs = adk_fixture(:ADK, "1")
            ref, ref_linop, oracle = adk_fixture(:ADK, "0")
            off, off_linop, control = adk_fixture(false, "0")
            @test input == ref == off
            @test linop == ref_linop == off_linop
            @testset "Native ADK dispatch and GC ownership" begin
                rate = only(r.ratefunc for r in rhs.resp if r isa Nonlinear.PlasmaCumtrapz)
                s = RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, 0.005)
                @test RK45._native_backend(s) === :cpu
                @test any(root -> root === rate.rust_handle, s._gc_roots)
                finalize(s._handle)
                @test s._handle.ptr == C_NULL
            end
            @testset "Julia ADK, native ADK and no-plasma control" begin
                compare_fixed(rhs, linop, input, 0.1, 0.005; oracle_rhs=oracle,
                              control, rtol=1e-10, effect_floor=1e-4)
            end
        end
    end
end
