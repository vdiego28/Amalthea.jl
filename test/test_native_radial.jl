using TestItems

@testitem "Native-Rust Phase 3 (radial, resident QDHT)" tags=[:rust] begin
    using Amalthea
    include("native_spatial.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_spatial_kerr(Grid.RealGrid, true)
    end
end
