using TestItems

@testitem "Native default workload actually runs natively" tags=[:rust] begin
    using Amalthea
    import Random: MersenneTwister
    import LinearAlgebra: norm
    include("backend_controls.jl")

    function check_output(output, length_m)
        @test output["z"] == [0.0, length_m]
        field = output["Eω"]
        @test size(field, 2) == 2
        @test all(isfinite, field)
        @test norm(field[:, 1]) > 0
        @test norm(field[:, 2] - field[:, 1]) > 1e-6norm(field[:, 1])
    end

    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        # Leave plasma, shot noise and every backend switch at their user
        # defaults. Plasma used to depend on the separate ionisation toggle.
        @testset "Default field-resolved prop_capillary (plasma on) uses RustNativeStepper" begin
            result = observed_solve(RK45.RustNativeStepper) do
                prop_capillary(125e-6, 0.02, :He, 1.0; λ0=800e-9, λlims=(200e-9, 4e-6),
                               trange=1e-12, energy=1e-7, τfwhm=30e-15, saveN=2,
                               rng=MersenneTwister(1234))
            end
            check_output(result, 0.02)
        end
        # Envelope noise used to force a Julia fallback.
        @testset "Default prop_gnlse (envelope, shotnoise on) uses RustNativeStepper" begin
            result = observed_solve(RK45.RustNativeStepper) do
                prop_gnlse(1.0, 1.0, [0.0, 0.0]; λ0=1550e-9, λlims=(1000e-9, 3000e-9),
                           trange=10e-12, τfwhm=100e-15, power=1e4, saveN=2,
                           rng=MersenneTwister(1234))
            end
            check_output(result, 1.0)
        end
    end
end
