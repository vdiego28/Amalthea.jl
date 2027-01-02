using TestItems

@testitem "Native-Rust Phase I item 6 (plasma, free-space)" tags=[:rust] begin
    using Amalthea
    include("native_spatial.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_spatial_plasma(false)
    end
end
