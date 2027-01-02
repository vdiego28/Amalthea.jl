using TestItems

@testitem "Native-Rust Phase 8 (default-flip + NativeIneligible fallback)" tags=[:rust] begin
    using Amalthea
    import LinearAlgebra: norm
    include("backend_controls.jl")

    function capillary(expected; native=nothing, gas=:He, saveN=2, kwargs...)
        output = observed_solve(expected; native) do
            prop_capillary(125e-6, 0.05, gas, 1.0; λ0=800e-9, λlims=(200e-9, 4e-6),
                           trange=1e-12, energy=1e-7, τfwhm=30e-15, saveN,
                           plasma=false, shotnoise=false, kwargs...)
        end
        @test output["z"] == collect(range(0, 0.05; length=saveN))
        field = output["Eω"]
        @test size(field, 2) == saveN
        @test all(isfinite, field)
        @test norm(field[:, 1]) > 0
        return field
    end

    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        @testset "Default and explicit native Kerr, endpoints and dense output" begin
            kw = (; raman=false, kerr=true)
            explicit = capillary(RK45.RustNativeStepper; native="1", kw...)
            default = capillary(RK45.RustNativeStepper; kw...)
            oracle = capillary(RK45.PreconStepper; native="0", kw...)
            @test explicit == default
            rel = norm(default[:, end] - oracle[:, end]) / norm(oracle[:, end])
            @test rel < 1e-9

            # Linear interpolation once missed the field between accepted
            # steps by 1–2% despite matching the endpoints. Test every save.
            dense = capillary(RK45.RustNativeStepper; native="1", saveN=50, kw...)
            ref = capillary(RK45.PreconStepper; native="0", saveN=50, kw...)
            worst = maximum(norm(a - b) / norm(b) for (a, b) in zip(eachcol(dense), eachcol(ref)))
            @test worst < 1e-9
            @test dense[:, [1, end]] ≈ explicit rtol=1e-9
            println("Default Kerr endpoint=$rel, worst dense save=$worst")
        end

        @testset "NativeIneligible falls back to Julia" begin
            # RealGrid Raman without THG is supported. It is the *Kerr*
            # variant in this combined response that requires fallback.
            kw = (; gas=:N2, raman=true, thg=false, rotation=false, vibration=true, kerr=true)
            default = capillary(RK45.PreconStepper; kw...)
            oracle = capillary(RK45.PreconStepper; native="0", kw...)
            rel = norm(default[:, end] - oracle[:, end]) / norm(oracle[:, end])
            println("Ineligible N2 fallback=$rel")
            @test rel < 1e-6
        end
    end
end
