using TestItems

@testitem "Julia-Rust Phase 5 GPU CUDA Dispatch" tags=[:rust] begin
    include("ffi_helpers.jl")
    required = get(ENV, "AMALTHEA_REQUIRE_CUDA_TESTS", "0") == "1"
    if !isfile(LIB_PATH)
        required && error("CUDA tests require a Rust library at $LIB_PATH")
        @test_skip isfile(LIB_PATH)
    else
        path = resolved_path(5)
        if required || path == 5
            @test path == 5
        else
            # Forced CUDA falls through Vulkan and then the CPU cascade.
            @test path == resolved_path(6)
            @test path in (1, 2, 3, 4, 6, 7)
            @test_skip "CUDA driver/device unavailable"
        end
    end
end
