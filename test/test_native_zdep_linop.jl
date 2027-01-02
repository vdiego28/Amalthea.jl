using TestItems

@testitem "Real-valued complex gas gradient metadata" tags=[:rust] begin
    using Amalthea
    include("native_gradient.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_complex_gradient()
    end
end

@testitem "Native-Rust Phase 7 (z-dependent linop, pressure-gradient capillary)" tags=[:rust] begin
    using Amalthea
    include("native_gradient.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_argon_gradient(false)
        @testset "Reduced waveguide loss" check_reduced_attenuation()
    end
end
