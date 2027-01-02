using TestItems

@testitem "Native-Rust CUDA free-space RealGrid Kerr (Plan 17)" tags=[:rust] begin
    using Amalthea
    include("cuda_spatial.jl")
    check_cuda_spatial(Grid.RealGrid, false)
end
