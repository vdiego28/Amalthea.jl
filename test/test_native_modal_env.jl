using TestItems

@testitem "Native-Rust Phase E.4 item 5 (modal, EnvGrid)" tags=[:rust] begin
    using Amalthea
    include("native_modal.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_envelope_modal()
    end
end
