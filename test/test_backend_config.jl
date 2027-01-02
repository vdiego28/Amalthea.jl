using TestItems

@testitem "BackendConfig / backend_report()" tags=[:rust] begin
    using Amalthea
    import Random: MersenneTwister
    include("backend_controls.jl")

    @testset "backend_config() defaults and truthiness" begin
        config = Amalthea.Config.backend_config
        with_backend_defaults() do
            defaults = config()
            @test defaults == Config.BackendConfig()
            @test defaults.gpu_dispatch == defaults.qdht_blas == :auto
            @testset "$key" for (key, name) in pairs(BACKEND_SWITCHES)
                @test getproperty(defaults, key) == (key == :native)
                # Each setting must change just its own field, even in the
                # same process. Only the exact string "1" enables a switch.
                for value in ("1", "0", "true", "typo")
                    withenv(name => value) do
                        @test config() == Config.BackendConfig(; key => (value == "1"))
                    end
                end
            end
            for (value, expected) in (("0", :off), ("off", :off), ("OFF", :off),
                                      ("1", :on), ("on", :on), ("On", :on),
                                      ("auto", :auto), ("typo", :auto))
                withenv("AMALTHEA_QDHT_BLAS" => value) do
                    @test config() == Config.BackendConfig(qdht_blas=expected)
                end
                withenv("AMALTHEA_NATIVE_GPU" => value) do
                    mode = value in ("off", "on") ? Symbol(value) : :auto
                    @test config() == Config.BackendConfig(gpu_dispatch=mode)
                end
            end
            @test config() == defaults
        end
    end

    # Exercise Julia even when the optional library is absent. The matching
    # default report is checked in test_native_default_workload.jl.
    @testset "backend_report() reflects native opt-out" begin
        result = observed_solve(RK45.PreconStepper; native="0") do
            prop_capillary(125e-6, 0.02, :He, 1.0; λ0=800e-9, λlims=(200e-9, 4e-6),
                           trange=1e-12, energy=1e-7, τfwhm=30e-15, saveN=2,
                           rng=MersenneTwister(1234))
        end
        @test result["z"] == [0, 0.02]
        @test all(isfinite, result["Eω"])
    end
end
