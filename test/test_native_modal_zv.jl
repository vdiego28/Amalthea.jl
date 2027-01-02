using TestItems

@testitem "Native-Rust Phase I.5a (modal, multi-mode ZeisbergerMode)" tags=[:rust] begin
    using Amalthea
    include("native_modal.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_mode_transfer(Antiresonant.ZeisbergerMode)
    end
end

@testitem "Native-Rust Phase I.5a (modal, multi-mode VincettiMode)" tags=[:rust] begin
    using Amalthea
    include("native_modal.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_mode_transfer(Antiresonant.VincettiMode)
    end
end
