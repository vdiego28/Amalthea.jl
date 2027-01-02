using TestItems

@testitem "Native-Rust Phase D.4 (Raman, radial)" tags=[:rust] begin
    using Amalthea
    include("native_raman.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_spatial_raman(Grid.RealGrid, :radial)
    end
end
