using TestItems

@testitem "Native-Rust Phase D.5 (free-space, z-dependent linop+normfun)" tags=[:rust] begin
    using Amalthea
    include("native_spatial.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_free_profile()
    end
end
