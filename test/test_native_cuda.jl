using TestItems

@testitem "Native-Rust GPU-resident stepper (CUDA, mode-avg Kerr)" tags=[:rust] begin
    using Amalthea
    include("cuda_mode_avg.jl")
    check_mode_avg(:kerr)
end

@testitem "Native-Rust GPU-resident stepper (CUDA, mode-avg ADK plasma)" tags=[:rust] begin
    using Amalthea
    include("cuda_mode_avg.jl")
    check_mode_avg(:adk)
end

@testitem "Native-Rust GPU-resident stepper (CUDA, mode-avg Kerr+plasma)" tags=[:rust] begin
    using Amalthea
    include("cuda_mode_avg.jl")
    @testset "PPT $gas" for gas in (:argon, :ppt)
        check_mode_avg(gas)
    end
end
