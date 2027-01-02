using TestItems

@testitem "Native-Rust Phase 4 (Raman, RealGrid)" tags=[:rust] begin
    using Amalthea
    include("native_raman.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_interface_raman()
    end
end
