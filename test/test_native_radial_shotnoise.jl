using TestItems

@testitem "Native-Rust Phase I item 1 (radial shot noise, RealGrid)" tags=[:rust] begin
    using Amalthea
    include("native_shotnoise.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_shotnoise(Grid.RealGrid, true)
    end
end
