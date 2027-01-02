using TestItems

@testitem "Native-Rust Phase I item 4 (radial gas mixture, RealGrid)" tags=[:rust] begin
    using Amalthea
    include("native_mixture.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_mixture(:radial)
    end
end
