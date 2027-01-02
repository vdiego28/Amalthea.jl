using TestItems

@testitem "Native-Rust CUDA free-space EnvGrid Kerr (Plan 18)" tags=[:rust] begin
    using Amalthea
    include("cuda_spatial.jl")
    check_cuda_spatial(Grid.EnvGrid, false)
end
