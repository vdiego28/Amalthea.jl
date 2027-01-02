using TestItems

@testitem "Native-Rust Phase I item 2 (ramanmodel=:SiO2, mode-avg EnvGrid)" tags=[:rust] begin
    using Amalthea
    include("native_gnlse.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_silica()
    end
end

@testitem "Native GNLSE sampled SDO across temporal grids" tags=[:rust] begin
    using Amalthea
    include("native_gnlse.jl")
    include("cuda_controls.jl")
    with_native_library() do
        @testset "CPU" check_sampled_raman(:cpu)
        with_cuda() do
            @testset "CUDA" check_sampled_raman(:cuda)
        end
    end
end
