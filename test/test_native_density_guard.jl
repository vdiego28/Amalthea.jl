using TestItems

@testitem "Native density z-independence guard" tags=[:rust] begin
    import Test: @test, @test_skip, @testset
    using Amalthea
    using Amalthea.RK45: RustNativeStepper
    include("backend_controls.jl")

    libpath = RK45._LIBAMALTHEA_RK45
    if !isfile(libpath)
        @test_skip "Rust library not found"
    else
        # Same mode-averaged setup as test_native_phase1.jl, but exercised
        # through the low-level API: a plain constant Array{ComplexF64} linop
        # paired with a z-varying densityfun. Julia's own TransModeAvg
        # re-evaluates densityfun(z) every stage and handles this correctly;
        # only the dedicated ZDepLinopMarcatili path re-evaluates it on the
        # native side too (Phase 7). Everything else bakes density(0) into a
        # constant and must now refuse eligibility (BACKLOG Phase B.3 /
        # REVIEW.md §3.4) rather than silently propagating the wrong physics.
        radius = 125e-6
        flength = 0.15
        gas = :He
        pressure = 1.0
        λ0 = 800e-9
        λlims = (200e-9, 4e-6)
        trange = 1e-12

        args = (radius, flength, gas, pressure)
        kw = (; λ0, λlims, trange, raman=false, plasma=false, kerr=true,
              shotnoise=false, energy=1e-6, τfwhm=30e-15)

        Eω, grid, linop, transform, FT, output = with_logger(NullLogger()) do
            Interface.prop_capillary_args(args...; kw...)
        end

        t0 = 0.0
        dt = 0.01

        @testset "z-varying densityfun is rejected" begin
            dens0 = transform.densityfun(0.0)
            @testset "$name" for (name, variation, length_m) in (
                ("linear", z -> 1 + z / flength, flength),
                ("only midpoint differs", z -> 1 + z * (flength - z), flength),
                ("only endpoint differs", z -> 1 + max(0, z - flength/2), flength),
                ("unknown length", z -> 1 + z * (2 - z), Inf))
                varied = NonlinearRHS.TransModeAvg(grid, transform.FT, transform.resp,
                    z -> dens0 * variation(z), transform.norm!, transform.aeff)
                check_ineligible("densityfun(z) is not z-independent") do
                    RustNativeStepper(varied, linop, copy(Eω), t0, dt; flength=length_m)
                end
            end
        end

        @testset "constant densityfun is still eligible" begin
            s_ru = with_backend_defaults() do
                RustNativeStepper(transform, linop, copy(Eω), t0, dt; flength)
            end
            @test RK45._native_backend(s_ru) === :cpu
            finalize(s_ru._handle)
            @test s_ru._handle.ptr == C_NULL
            @test_throws "no live native backend" RK45._native_backend(s_ru)
        end
    end
end
