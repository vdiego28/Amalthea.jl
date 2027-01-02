using TestItems

@testitem "Native-Rust S2 Phase 4 (modal RHS threading, bit-identical)" tags=[:rust] begin
    using Amalthea
    include("native_modal.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_modal_workers()
    end
end
