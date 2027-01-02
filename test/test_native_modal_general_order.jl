using TestItems

@testitem "Native-Rust Phase E.1 (modal, general mode orders)" tags=[:rust] begin
    using Amalthea
    include("native_modal.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_modal_orders(false)
    end
end
