using TestItems

@testitem "Native-Rust Phase D.4 (Raman, modal)" tags=[:rust] begin
    using Amalthea
    include("native_modal.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_modal_raman()
    end
end
