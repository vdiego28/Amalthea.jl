using TestItems

@testitem "Native-Rust Phase 0 (callback-free stepper)" tags=[:rust] begin
    using Amalthea
    include("native_comparison.jl")

    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        n = 128
        linop = ComplexF64[(-0.1 + 0.5im) * i for i in 1:n]
        y0 = ComplexF64[sin(0.1*i) + im*cos(0.1*i) for i in 1:n]
        exact(z) = y0 .* exp.(linop .* z)
        f_noop!(out, y, t) = fill!(out, 0)
        julia_stepper() = RK45.PreconStepper(f_noop!, linop, copy(y0), 0.0, 1e-3)
        native_stepper() = RK45.RustNativeStepper(linop, copy(y0), 0.0, 1e-3)

        @testset "Five adaptive no-response steps" begin
            jl, ru = julia_stepper(), native_stepper()
            for _ in 1:5
                check_step!(jl, ru)
                @test jl.dtn ≈ ru.dtn
                @test jl.err == ru.err == 0
                @test jl.errlast == ru.errlast == 0
                @test ru.yn ≈ exact(ru.tn) rtol=1e-13
            end
            finalize(ru._handle)
            @test ru._handle.ptr == C_NULL
        end

        @testset "Signed phase and attenuation through the final distance" begin
            jl, ru = julia_stepper(), native_stepper()
            result = check_solve!(jl, ru, 5.0)
            @test result.native ≈ exact(5.0) rtol=1e-13
            @test ru.yn ≈ exact(ru.tn) rtol=1e-13
            finalize(ru._handle)
        end
    end
end
