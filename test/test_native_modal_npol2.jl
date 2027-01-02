using TestItems

@testitem "Native-Rust Phase E.4 (modal, npol=2)" tags=[:rust] begin
    using Amalthea
    include("native_modal.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_vector_modal()
    end
end
