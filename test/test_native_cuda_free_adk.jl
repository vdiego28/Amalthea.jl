using TestItems

@testitem "Native-Rust CUDA free-space RealGrid thresholded ADK plasma (Plan 20)" tags=[:rust] begin
    using Amalthea
    include("cuda_plasma.jl")
    check_cuda_plasma(false, true)
end
