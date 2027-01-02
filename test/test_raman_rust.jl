using TestItems

@testitem "Rust Raman equivalence" tags=[:rust] begin
    using Amalthea
    import Logging
    import LinearAlgebra: norm

    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        Ω, τ2 = 1e13, 50e-15  # rad/s, s
        dt = 1e-15
        t = collect(range(0.0; step=dt, length=1024))
        oscillator = Raman.RamanRespNormedSingleDampedOscillator(1.0, Ω, τ2)
        response = Raman.CombinedRamanResponse(t, [oscillator])
        make_handle(r) = Interface._make_rust_raman_handle_from_response(r, dt)

        @testset "Kernel eligibility" begin
            withenv("AMALTHEA_USE_RUST_RAMAN" => nothing) do
                @test isnothing(make_handle(response))
            end
            withenv("AMALTHEA_USE_RUST_RAMAN" => "1") do
                variable = Raman.RamanRespSingleDampedOscillator(1.0, Ω, ρ -> τ2/ρ)
                @test isnothing(make_handle(Raman.CombinedRamanResponse(t, [variable])))
                @test isnothing(make_handle(oscillator))
                @test isnothing(Nonlinear._make_rust_raman_handle(Float64[], Float64[], Float64[], dt))
            end
        end
        handle = withenv("AMALTHEA_USE_RUST_RAMAN" => "1") do
            @test_logs min_level=Logging.Warn make_handle(response)
        end
        @test handle isa Nonlinear.RustRamanHandle
        @test handle.ptr != C_NULL
        jl = Nonlinear.RamanPolarField(t, response)
        ru = Nonlinear.RamanPolarField(t, response; rust_handle=handle)
        @test isnothing(jl.rust_handle)
        @test ru.rust_handle === handle
        E = @. exp(-((t - 300e-15)/80e-15)^2)
        reference = zeros(length(t))
        actual = zeros(length(t))
        jl(reference, E, 1.0)
        @test_logs min_level=Logging.Warn ru(actual, E, 1.0)

        @testset "Windowed FFT convolution versus time-domain oscillator" begin
            # The ADE linearly interpolates the driving intensity. Keep
            # pointwise checks over the pulse and bound the tails globally.
            peak = maximum(abs, reference)
            @test peak > 0 && all(isfinite, actual)
            strong = abs.(reference) .>= 1e-3peak
            @test count(strong) > 10
            worst = maximum(abs.((actual[strong] .- reference[strong]) ./ reference[strong]))
            full = norm(actual - reference) / norm(reference)
            @test worst < 3e-3
            @test full < 3e-4
            println("Raman strong-point error=$worst, full signal=$full")
        end
        @testset "Independent calls, density scaling and additive output" begin
            zero_drive = zeros(length(E))
            offset = fill(0.25, length(E))
            @test_logs min_level=Logging.Warn begin
                ru(offset, zero_drive, 2.0)
                @test all(==(0.25), offset)
                ru(offset, -E, 2.0)
                @test offset ≈ 0.25 .- 2 .* actual rtol=1e-13
                repeated = zeros(length(E))
                ru(repeated, E, 1.0)
                @test repeated == actual
            end
        end
        finalize(handle)
        @test handle.ptr == C_NULL
    end
end
