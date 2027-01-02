using TestItems

@testitem "Native-Rust CUDA modal RealGrid Kerr (Plan 14)" tags=[:rust] begin
    using Amalthea
    include("cuda_modal.jl")
    check_cuda_modal(Grid.RealGrid)
end
