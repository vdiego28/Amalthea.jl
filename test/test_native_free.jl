using TestItems

@testitem "Native-Rust Phase 6 (free-space, 3-D FFT)" tags=[:rust] begin
    using Amalthea
    include("native_spatial.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_spatial_kerr(Grid.RealGrid, false)
    end
end
