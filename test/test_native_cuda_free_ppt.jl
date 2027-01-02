using TestItems

@testitem "Native-Rust CUDA free-space RealGrid PPT plasma (Plan 19)" tags=[:rust] begin
    using Amalthea
    include("cuda_plasma.jl")
    check_cuda_plasma(false, false)
end
