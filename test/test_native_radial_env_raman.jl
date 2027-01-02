using TestItems

@testitem "Native-Rust radial-env Raman (RamanPolarEnv, TransRadial)" tags=[:rust] begin
    using Amalthea
    include("native_raman.jl")
    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        check_spatial_raman(Grid.EnvGrid, :radial)
    end
end
