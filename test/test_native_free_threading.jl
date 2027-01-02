using TestItems

@testitem "Native-Rust S2 item 4 (free-space 3-D FFT threading, bit-identical)" tags=[:rust] begin
    using Amalthea
    include("native_spatial.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        @testset "$grid_type, one and four FFT workers" for grid_type in (Grid.RealGrid, Grid.EnvGrid)
            with_backend_defaults() do
                (; rhs, linop, input, grid, dt) = spatial_kerr(grid_type, false;
                                                               threaded=true, distance=0.004)
                compare_threads(rhs, linop, input, grid.zmax, dt;
                                gc_cycles=grid isa Grid.RealGrid ? 4 : 0)
            end
        end
    end
end
