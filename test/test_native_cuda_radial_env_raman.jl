using TestItems

@testitem "Native-Rust CUDA radial EnvGrid SDO Raman" tags=[:rust] begin
    using Amalthea
    include("cuda_spatial_raman.jl")
    check_cuda_spatial_raman(Grid.EnvGrid, :radial)
end
