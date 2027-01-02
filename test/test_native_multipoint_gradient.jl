using TestItems

@testitem "Native-Rust Phase F.3 (multi-point pressure gradient)" tags=[:rust] begin
    using Amalthea
    include("native_gradient.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_argon_gradient(true)
    end
end
