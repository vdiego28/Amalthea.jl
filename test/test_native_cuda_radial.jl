using TestItems

@testitem "Native-Rust GPU-resident stepper (CUDA, radial RealGrid Kerr)" tags=[:rust] begin
    using Amalthea
    include("cuda_spatial.jl")
    check_cuda_spatial(Grid.RealGrid, true)
end
