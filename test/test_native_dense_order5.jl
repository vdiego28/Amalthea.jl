using TestItems

@testitem "Native-Rust dense output: order-5 continuous extension (BACKLOG S5 item 3)" tags=[:rust] begin
    using Amalthea
    include("native_dense.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        with_backend_defaults(() -> check_dense_order(:cpu))
    end
end

@testitem "Native-Rust dense output: order-5 extra stages in every geometry (BACKLOG S5 item 3)" tags=[:rust] begin
    using Amalthea
    include("native_dense.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        with_backend_defaults(check_dense_geometries)
    end
end

@testitem "Native-Rust dense output: GPU-resident backend (BACKLOG S5 item 3)" tags=[:rust] begin
    using Amalthea
    include("native_dense.jl")
    check_cuda_dense()
end
