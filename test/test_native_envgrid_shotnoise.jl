using TestItems

@testitem "Native-Rust Phase I item 1 (mode-averaged shot noise, EnvGrid)" tags=[:rust] begin
    using Amalthea
    include("native_shotnoise.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_shotnoise(Grid.EnvGrid, false)
    end
end

@testitem "Native-Rust Phase I item 1 (radial shot noise, EnvGrid)" tags=[:rust] begin
    using Amalthea
    include("native_shotnoise.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_shotnoise(Grid.EnvGrid, true)
    end
end
