using TestItems

@testitem "Native-Rust Phase D.1 (EnvGrid radial, resident QDHT)" tags=[:rust] begin
    using Amalthea
    include("native_spatial.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_spatial_kerr(Grid.EnvGrid, true)
    end
end
