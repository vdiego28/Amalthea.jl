using TestItems

@testitem "Rust PPT ionization equivalence" tags=[:rust] begin
    using Amalthea
    import Logging

    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        # A real helium LUT without a disk cache. The constructor filters
        # underflowed knots, so use its actual range for boundary probes.
        knots = collect(range(1e9, 5e10; length=512))
        rates = Ionisation.ionrate_PPT.(:He, 800e-9, knots)
        function lookup(native, kernel)
            withenv("AMALTHEA_USE_RUST_NATIVE" => native,
                    "AMALTHEA_USE_RUST_IONISATION" => kernel) do
                @test_logs min_level=Logging.Warn Ionisation.IonRatePPTAccel(knots, rates)
            end
        end
        jl = lookup("0", "0")
        ru = lookup("0", "1")
        @test isnothing(jl.rust_handle)
        @test ru.rust_handle isa Ionisation.RustIonizationHandle
        @test ru.rust_handle.ptr != C_NULL
        @test jl.Emin == ru.Emin == knots[findfirst(>(0), rates)]
        @test jl.Emax == ru.Emax == last(knots)

        @testset "Default resident solver also requests the LUT" begin
            default = lookup(nothing, nothing)
            @test default.rust_handle isa Ionisation.RustIonizationHandle
            @test default.rust_handle.ptr != C_NULL
            finalize(default.rust_handle)
            @test default.rust_handle.ptr == C_NULL
            @test isnothing(lookup("0", nothing).rust_handle)
        end

        @testset "Signed rates, knots, exact cutoffs and clamping" begin
            lo, hi = jl.Emin, jl.Emax
            samples = [0.0, lo/10, prevfloat(lo), lo, nextfloat(lo), 2e10,
                       prevfloat(hi), hi, nextfloat(hi), 1.5hi]
            append!(samples, range(1.01lo, 0.99hi; length=200))
            append!(samples, knots)
            fields = vcat(samples, -samples)
            reference = fill(NaN, length(fields))
            actual = copy(reference)
            jl(reference, fields)
            @test_logs min_level=Logging.Warn ru(actual, fields)
            @test all(isfinite, actual) && all(>=(0), actual)
            @test reference == jl.(fields)
            @test all(isapprox.(actual, reference; rtol=1e-8, atol=0))
            @test actual[1:length(samples)] == actual[length(samples)+1:end]
            @test all(iszero, actual[1:3])
            @test actual[4] > 0
            @test actual[6] ≈ jl(2e10) rtol=1e-8
            @test ru(2e10) == jl(2e10)  # scalar evaluation stays in Julia
            @test actual[8] == actual[9] == actual[10]
            @test actual[8] ≈ last(rates) rtol=1e-12
            @test actual[end-length(knots)+1:end] ≈ rates rtol=1e-12

            # Non-contiguous arrays must use the safe Julia fallback.
            out = fill(-1.0, 2length(fields))
            ru(view(out, 1:2:length(out)), fields)
            @test out[1:2:end] == reference
            @test all(==(-1), out[2:2:end])
            positive = reference .> 0
            println("PPT maximum relative error=",
                    maximum(abs.((actual[positive] .- reference[positive]) ./ reference[positive])))
        end
        finalize(ru.rust_handle)
        @test ru.rust_handle.ptr == C_NULL
    end
end
