using TestItems

@testitem "Native-Rust Phase 5 (modal, resident libcubature)" tags=[:rust] begin
    using Amalthea
    include("native_modal.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_mode_transfer()
        check_higher_radial_modes()
    end
end
