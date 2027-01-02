using TestItems

@testitem "Native-Rust CUDA mode-averaged SDO Raman" tags=[:rust] begin
    using Amalthea
    include("cuda_raman.jl")
    check_cuda_raman()
end
