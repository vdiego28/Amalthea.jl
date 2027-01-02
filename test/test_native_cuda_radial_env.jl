using TestItems

@testitem "Native-Rust GPU-resident stepper (CUDA, radial EnvGrid Kerr)" tags=[:rust] begin
    using Amalthea
    include("cuda_spatial.jl")
    check_cuda_spatial(Grid.EnvGrid, true)
end
