using TestItems

@testitem "Rust PreconStepper equivalence" tags=[:rust] begin
    import Test: @test, @testset, @test_throws
    using Amalthea
    include("backend_controls.jl")
    import LinearAlgebra: norm
    import Random: MersenneTwister
    using Amalthea.RK45: PreconStepper, RustNativeStepper,
                         RustPreconStepper, maxnorm, step!, weaknorm

    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        # A deterministic time-only RHS whose embedded error is spread over nine
        # components while the state norm is anchored by one unit component. This
        # makes the choice of error norm observable: maxnorm accepts the initial
        # trial while weaknorm rejects it.
        amplitude = 3.4
        y0 = zeros(ComplexF64, 10)
        y0[1] = 1
        linop = zeros(ComplexF64, length(y0))
        function distributed_error_rhs!(out, _, t)
            fill!(out, amplitude * t^4)
            out[1] = 0
            nothing
        end

        @testset "Unavailable runtime callbacks" begin
            @test RK45._callbacks_ready()
            for slot in (RK45._FBAR_CPTR, RK45._PROP_CPTR)
                ptr = slot[]
                direct = RustPreconStepper(distributed_error_rhs!, linop, copy(y0), 0.0, 1.0)
                try
                    slot[] = C_NULL
                    @test_throws "initialized RK45 callbacks" step!(direct)
                    _, values, _ = observed_solve(PreconStepper; native="0", legacy="1") do
                        RK45.solve_precon(distributed_error_rhs!, linop, copy(y0), 0.0, 0.5, 0.5;
                                          rtol=1e-3, atol=0.0, output=true, outputN=2)
                    end
                    @test values[2:end, end] ≈ fill(amplitude*0.5^5/5, 9) rtol=1e-12
                finally
                    slot[] = ptr
                end
                @test RK45._callbacks_ready()
            end
        end

        @testset "Unsupported norm routes to the Julia oracle" begin
            s_max = PreconStepper(distributed_error_rhs!, linop, copy(y0), 0.0, 1.0;
                                  rtol=1e-3, atol=0.0, norm=maxnorm)
            s_weak = PreconStepper(distributed_error_rhs!, linop, copy(y0), 0.0, 1.0;
                                   rtol=1e-3, atol=0.0, norm=weaknorm)
            @test step!(s_max)
            @test !step!(s_weak)
            @test 0.89 < s_max.err < 0.90
            @test 1.17 < s_weak.err < 1.19

            for ctor in (RustPreconStepper, RustNativeStepper)
                check_ineligible("norm === weaknorm") do
                    ctor(distributed_error_rhs!, linop, copy(y0), 0.0, 1.0; norm=maxnorm)
                end
            end
            z, values, trials = observed_solve(PreconStepper; native="1", legacy="1") do
                RK45.solve_precon(distributed_error_rhs!, linop, copy(y0), 0.0, 1.0, 0.5;
                                  rtol=1e-3, atol=0.0, norm=maxnorm, output=true, outputN=2)
            end
            @test trials == 1
            @test z == [0.0, 0.5]
            @test values[1, :] == [1, 1]
            @test values[2:end, end] ≈ fill(amplitude*0.5^5/5, 9) rtol=1e-12
        end

        @testset "Legacy Rust locextrap=false matches Julia" begin
            common = (; rtol=1e-2, atol=0.0, locextrap=false)
            s_jl = PreconStepper(distributed_error_rhs!, linop, copy(y0), 0.0, 1.0;
                                 common...)
            s_ru = RustPreconStepper(distributed_error_rhs!, linop, copy(y0), 0.0, 1.0;
                                     common...)
            s_true = PreconStepper(distributed_error_rhs!, linop, copy(y0), 0.0, 1.0;
                                   rtol=1e-2, atol=0.0, locextrap=true)

            @test step!(s_jl)
            @test step!(s_ru)
            @test step!(s_true)
            @test s_true.yn[2:end] ≈ fill(amplitude / 5, 9) rtol=1e-13
            @test s_ru.ok == s_jl.ok
            @test isapprox(s_ru.err, s_jl.err; rtol=1e-13)
            @test isapprox(s_ru.dtn, s_jl.dtn; rtol=1e-13)
            @test norm(s_ru.yn - s_jl.yn) / norm(s_jl.yn) < 1e-13
            @test norm(s_jl.yn - s_true.yn) / norm(s_jl.yn) > 1e-5

            # Rejection must restore the old field even though the error was
            # evaluated against the embedded fourth-order candidate.
            rejected_jl = PreconStepper(distributed_error_rhs!, linop, copy(y0),
                                        0.0, 1.0;
                                        rtol=1e-4, atol=0.0, locextrap=false)
            rejected_ru = RustPreconStepper(distributed_error_rhs!, linop, copy(y0),
                                            0.0, 1.0;
                                            rtol=1e-4, atol=0.0, locextrap=false)
            @test !step!(rejected_jl)
            @test !step!(rejected_ru)
            @test rejected_jl.yn == y0
            @test rejected_ru.yn == y0
            @test isapprox(rejected_ru.err, rejected_jl.err; rtol=1e-13)
            @test isapprox(rejected_ru.dtn, rejected_jl.dtn; rtol=1e-13)

            # Fixed accepted steps exercise stage-0 re-evaluation in false mode.
            fixed = (; rtol=1e-2, atol=0.0, locextrap=false,
                     min_dt=0.25, max_dt=0.25)
            multi_jl = PreconStepper(distributed_error_rhs!, linop, copy(y0),
                                     0.0, 0.25; fixed...)
            multi_ru = RustPreconStepper(distributed_error_rhs!, linop, copy(y0),
                                         0.0, 0.25; fixed...)
            for _ in 1:4
                @test step!(multi_jl)
                @test step!(multi_ru)
            end
            @test norm(multi_ru.yn - multi_jl.yn) / norm(multi_jl.yn) < 1e-13
        end

        @testset "Legacy nonlinear false-mode endpoint and restart" begin
            nonlinear! = (out, y, _) -> (out .= y.^2)
            @testset "linear term $a" for a in (0.0, -0.7)
                fixed = (; locextrap=false, rtol=1e6, atol=0.0,
                           min_dt=0.25, max_dt=0.25)
                jl = PreconStepper(nonlinear!, ComplexF64[a], ComplexF64[1], 0.0, 0.25;
                                    fixed...)
                ru = RustPreconStepper(nonlinear!, ComplexF64[a], ComplexF64[1], 0.0, 0.25;
                                        fixed...)
                @test step!(jl)
                @test step!(ru)
                @test ru.yn ≈ jl.yn rtol=1e-13
                y5 = jl.y + jl.dt * sum(RK45.b5[i]*jl.ks[i] for i in 1:7)
                y5 .*= exp(a*jl.dt)
                @test norm(y5-jl.yn) > 1e-10
                stages = deepcopy((jl.ks, ru.ks))
                for stepper in (jl, ru)
                    @test RK45.interpolate(stepper, prevfloat(stepper.tn)) ≈ stepper.yn rtol=1e-13
                end
                values = [(copy(RK45.interpolate(jl, jl.t+σ*jl.dt)),
                           copy(RK45.interpolate(ru, ru.t+σ*ru.dt))) for σ in (0.25, 0.75, 0.25)]
                for (oracle, computed) in values
                    @test computed ≈ oracle rtol=1e-13
                end
                @test values[1] == values[3]
                @test values[1] != values[2]
                @test stages == (jl.ks, ru.ks)
                fresh = RustPreconStepper(nonlinear!, ComplexF64[a], copy(ru.yn), ru.tn,
                                           ru.dtn; fixed...)
                @test step!(jl)
                @test step!(ru)
                @test step!(fresh)
                @test ru.yn ≈ fresh.yn rtol=1e-13
                @test ru.yn ≈ jl.yn rtol=1e-13

                # The cache must also remain valid through rejected retries.
                ru.rtol = jl.rtol = 1e-12
                ru.min_dt = jl.min_dt = 0.0
                endpoint = copy(ru.yn)
                @test !step!(ru)
                @test !step!(jl)
                @test ru.yn == endpoint
                # Each controller may choose a slightly different retry time.
                # Compare each retry to a fresh solver at its own requested time.
                for (ctor, s) in ((PreconStepper, jl), (RustPreconStepper, ru))
                    for _ in 1:20
                        retry = ctor(nonlinear!, ComplexF64[a], copy(s.yn), s.tn, s.dtn;
                                     locextrap=false, rtol=s.rtol, atol=0.0,
                                     min_dt=0.0, max_dt=s.max_dt)
                        retry.errlast = s.errlast
                        @test step!(s) == step!(retry)
                        @test s.yn ≈ retry.yn rtol=1e-13
                        s.ok && break
                    end
                    @test s.ok
                end
            end
        end

        # ─────────────────────────────────────────────────────────────────────────
        # Integration: run the same capillary simulation with Julia and Rust steppers
        # and compare the final output field spectrum.
        # ─────────────────────────────────────────────────────────────────────────
        @testset "Full capillary simulation equivalence" begin
            # A short run with Kerr nonlinearity — enough to exercise all 6 Runge-Kutta
            # stages, FSAL propagation, PI step control, and dense-output interpolation.
            radius = 125e-6; L = 0.1; gas = :Ar; pres = 1.0
            λ0 = 800e-9; τ = 30e-15; energy = 1e-7

            # Match the full propagation sequence, including window callbacks.
            # Adaptive controllers can select different steps after FP reassociation;
            # the fixed-step comparison follows TESTING.md §3 without relaxing parity.
            function seeded_simulation()
                setup = Interface.prop_capillary_args(radius, L, gas, pres;
                    λ0, τfwhm=τ, energy, modes=:HE11, loss=false,
                    saveN=2, trange=0.5e-12, rng=MersenneTwister(42),
                    λlims=(200e-9, 4e-6))
                initial = copy(setup[1])
                Amalthea.run(setup...; init_dz=1e-3, min_dz=1e-3, max_dz=1e-3)
                initial, setup[end]
            end

            initial_julia, out_julia = observed_solve(seeded_simulation, PreconStepper;
                                                       native="0", legacy="0")
            initial_rust, out_rust = observed_solve(seeded_simulation, RustPreconStepper;
                                                     native="0", legacy="1")
            @test initial_julia == initial_rust
            @test out_julia["z"] == out_rust["z"] == [0.0, L]
            Eω_julia = out_julia["Eω"][:, end]
            Eω_rust = out_rust["Eω"][:, end]
            @test norm(Eω_julia - initial_julia) > 1e-6norm(initial_julia)
            rel_err = norm(Eω_rust - Eω_julia) / norm(Eω_julia)
            println("Seeded fixed-step Julia/legacy capillary relative error: ", rel_err)
            @test rel_err < 1e-6
        end
    end
end
