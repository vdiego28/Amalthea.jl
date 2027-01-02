using TestItems

@testitem "Native-Rust Phase F.1 (Raman thg=false, mode-avg/radial/modal)" tags=[:rust] begin
    using Amalthea
    include("native_raman.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_raman_harmonics()
    end
end
