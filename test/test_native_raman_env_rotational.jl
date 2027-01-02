using TestItems

@testitem "Native-Rust Phase F.2 (envelope Raman + rotational multi-oscillator)" tags=[:rust] begin
    using Amalthea
    include("native_raman.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_molecular_response()
    end
end
