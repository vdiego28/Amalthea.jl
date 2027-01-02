using TestItems

@testitem "Native-Rust Phase F.4 (gas mixtures, mode-avg Kerr)" tags=[:rust] begin
    using Amalthea
    include("native_mixture.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_mixture(:average)
    end
end
