using TestItems

@testitem "Native-Rust Phase E.3 (modal, full=true 2-D integral)" tags=[:rust] begin
    using Amalthea
    include("native_modal.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_modal_orders(true)
    end
end
