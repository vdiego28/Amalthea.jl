using TestItems

@testitem "Native-Rust CUDA free-space RealGrid SDO Raman" tags=[:rust] begin
    using Amalthea
    include("cuda_spatial_raman.jl")
    check_cuda_spatial_raman(Grid.RealGrid, :free)
end
