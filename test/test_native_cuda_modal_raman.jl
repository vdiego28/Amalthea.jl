using TestItems

@testitem "Native-Rust CUDA modal RealGrid SDO Raman (Plan 16)" tags=[:rust] begin
    using Amalthea
    include("cuda_modal.jl")
    check_cuda_modal(Grid.RealGrid; raman=true)
end
