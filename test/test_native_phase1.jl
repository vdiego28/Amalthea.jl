using TestItems

@testitem "Native-Rust Phase 1 (mode-avg Kerr, RealGrid)" tags=[:rust] begin
    import Test: @test, @test_skip, @testset
    using Amalthea
    using Amalthea.RK45: PreconStepper, RustNativeStepper, step!, solve
    include("native_comparison.jl")

    libpath = RK45._LIBAMALTHEA_RK45
    if !isfile(libpath)
        @test_skip "Rust library not found"
    else
        # ── Test Geometry & Setup ─────────────────────────────────────────────
        radius = 125e-6
        flength = 0.15
        gas = :He
        pressure = 1.0
        λ0 = 800e-9
        λlims = (200e-9, 4e-6)
        trange = 1e-12

        args = (radius, flength, gas, pressure)
        kw = (; λ0, λlims, trange, raman=false, plasma=false, kerr=true, shotnoise=false, energy=1e-6, τfwhm=30e-15)

        Eω, grid, linop, transform, _, _ = with_backend_defaults() do
            with_logger(NullLogger()) do
                Interface.prop_capillary_args(args...; kw...)
            end
        end

        t0 = 0.0
        dt = 0.01 # 10 mm step size to get error far above machine precision floor

        withenv("AMALTHEA_NATIVE_GPU" => "off") do
            @test !RK45._gpu_native_eligible(transform, linop, length(Eω))

            @testset "Single-step equivalence (~1e-13)" begin
                s_jl = PreconStepper(transform, linop, copy(Eω), t0, dt, rtol=1e-6, atol=1e-10)
                s_ru = RustNativeStepper(transform, linop, copy(Eω), t0, dt, rtol=1e-6, atol=1e-10)

                check_step!(s_jl, s_ru)
                @test s_jl.dtn ≈ s_ru.dtn rtol=1e-11
                @test s_jl.err ≈ s_ru.err rtol=1e-11
                @test s_jl.errlast ≈ s_ru.errlast rtol=1e-11

                @test relative_error(s_jl.yn, Eω .* exp.(linop .* dt)) > 1e-13
            end

            @testset "locextrap=false propagates the embedded fourth-order state" begin
                false_kw = (; rtol=1e-6, atol=1e-10, locextrap=false)
                s_jl = PreconStepper(transform, linop, copy(Eω), t0, dt; false_kw...)
                s_ru = RustNativeStepper(transform, linop, copy(Eω), t0, dt; false_kw...)
                s_true = PreconStepper(transform, linop, copy(Eω), t0, dt;
                                       rtol=1e-6, atol=1e-10, locextrap=true)

                @test step!(s_jl)
                @test step!(s_ru)
                @test step!(s_true)
                @test isapprox(s_ru.err, s_jl.err; rtol=1e-11)
                @test isapprox(s_ru.dtn, s_jl.dtn; rtol=1e-11)
                @test norm(s_ru.yn - s_jl.yn) / norm(s_jl.yn) < 1e-13
                # The fourth- and fifth-order candidates differ materially at this step size;
                # without this check a backend that ignored `locextrap` could pass.
                @test norm(s_jl.yn - s_true.yn) / norm(s_jl.yn) > 1e-12

                # Endpoint continuity and a fresh restart are independent of
                # Julia/native agreement: both previously shared invalid k7 reuse.
                samples = [(copy(RK45.interpolate(s_jl, s_jl.t + σ*s_jl.dt)),
                            copy(RK45.interpolate(s_ru, s_ru.t + σ*s_ru.dt)))
                           for σ in (0.25, 0.75, 0.25)]
                for (oracle, native) in samples
                    @test relative_error(native, oracle) < 1e-13
                end
                @test samples[1] == samples[3]
                @test samples[1][1] != samples[2][1]
                for s in (s_jl, s_ru)
                    endpoint = copy(s.yn)
                    @test relative_error(RK45.interpolate(s, prevfloat(s.tn)), endpoint) < 1e-13
                end
                for (ctor, s) in ((PreconStepper, s_jl), (RustNativeStepper, s_ru))
                    fresh = ctor(transform, linop, copy(s.yn), s.tn, s.dtn; false_kw...)
                    fresh.errlast = s.errlast
                    @test step!(s) == step!(fresh)
                    @test norm(s.yn-fresh.yn)/norm(fresh.yn) < 1e-13
                    @test s.err ≈ fresh.err rtol=1e-10
                end

                # A deliberately rejected trial must use the same candidate for
                # its norm and then restore the resident field transactionally.
                dt_reject = 0.1
                rejected_jl = PreconStepper(transform, linop, copy(Eω), t0, dt_reject;
                                            rtol=1e-6, atol=1e-10,
                                            locextrap=false)
                rejected_ru = RustNativeStepper(transform, linop, copy(Eω), t0, dt_reject;
                                                rtol=1e-6, atol=1e-10,
                                                locextrap=false)
                @test !step!(rejected_jl)
                @test !step!(rejected_ru)
                @test rejected_jl.yn == Eω
                @test rejected_ru.yn == Eω
                @test isapprox(rejected_ru.err, rejected_jl.err; rtol=1e-11)
                @test isapprox(rejected_ru.dtn, rejected_jl.dtn; rtol=1e-11)

                for _ in 1:20
                    @test step!(rejected_ru) == step!(rejected_jl)
                    @test norm(rejected_ru.yn-rejected_jl.yn)/norm(Eω) < 1e-13
                    rejected_ru.ok && break
                end
                @test rejected_ru.ok

                # Four fixed accepted steps exercise stage-0 re-evaluation.
                fixed_kw = (; rtol=1e-6, atol=1e-10, locextrap=false,
                            max_dt=dt, min_dt=dt)
                multi_jl = PreconStepper(transform, linop, copy(Eω), t0, dt;
                                         fixed_kw...)
                multi_ru = RustNativeStepper(transform, linop, copy(Eω), t0, dt;
                                             fixed_kw...)
                for _ in 1:4
                    @test step!(multi_jl)
                    @test step!(multi_ru)
                end
                @test norm(multi_ru.yn - multi_jl.yn) / norm(multi_jl.yn) < 1e-13
                full_jl = PreconStepper(transform, linop, copy(Eω), t0, dt; fixed_kw...)
                full_ru = RustNativeStepper(transform, linop, copy(Eω), t0, dt; fixed_kw...)
                tj, yj, _ = solve(full_jl, flength; output=true, outputN=21)
                tr, yr, _ = solve(full_ru, flength; output=true, outputN=21)
                @test tj == tr == collect(range(0, flength; length=21))
                @test norm(yr-yj)/norm(yj) < 1e-6
            end

            @testset "Full-solve equivalence (~1e-6)" begin
                # Fixed step size (max_dt=min_dt=dt): the adaptive PI controller's
                # embedded error estimate is a near-total cancellation (b5-b4=0),
                # so tiny FP-summation-order differences between Julia and Rust
                # can amplify into different dt choices, sending the two adaptive
                # integrators down different step paths that land at different z
                # (see docs/dev/native-port/PORT_LOG.md). Forcing an identical step-size
                # sequence isolates genuine multi-step state-accumulation error.
                s_jl = PreconStepper(transform, linop, copy(Eω), t0, dt, rtol=1e-6, atol=1e-10,
                                      max_dt=dt, min_dt=dt)
                s_ru = RustNativeStepper(transform, linop, copy(Eω), t0, dt, rtol=1e-6, atol=1e-10,
                                      max_dt=dt, min_dt=dt)

                result = check_solve!(s_jl, s_ru, flength)
                check_effect(result.native, result.oracle, Eω .* exp.(linop .* flength), 1e-6)
            end

        end # withenv("AMALTHEA_NATIVE_GPU" => "off")
    end
end
