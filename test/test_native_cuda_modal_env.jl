using TestItems

@testitem "Native-Rust CUDA modal EnvGrid Kerr (Plan 15)" tags=[:rust] begin
    using Amalthea
    include("cuda_modal.jl")
    check_cuda_modal(Grid.EnvGrid)
end
