using TestItems

@testitem "Native-Rust GPU-resident stepper (CUDA, radial RealGrid thresholded ADK)" tags=[:rust] begin
    using Amalthea
    include("cuda_plasma.jl")
    check_cuda_plasma(true, true)
end
