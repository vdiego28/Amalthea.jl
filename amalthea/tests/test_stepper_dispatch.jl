using TestItems

@testitem "Julia-Rust Phase 3 Integration (Stepper & Dispatch)" tags=[:rust] begin
    include("ffi_helpers.jl")
    if !isfile(LIB_PATH)
        @test_skip isfile(LIB_PATH)
    else
        # Auto must resolve to a concrete backend, including portable on
        # machines without a device, driver, or the optional SIMD features.
        @test resolved_path(0) in 1:7
        @test resolved_path(7) == 7
        @test resolved_path(99) == 7
        @test hardware_path(C_NULL) == -1
        @test isnothing(free_engine(C_NULL))
    end
end
