using TestItems

@testitem "Julia-Rust FFI Verification" tags=[:rust] begin
    include("ffi_helpers.jl")
    if !isfile(LIB_PATH)
        @test_skip isfile(LIB_PATH)
    else
        # Julia converts the array to a Ptr{ComplexF64} for this entry point.
        # Keep the raw Ptr{Float64} and partial-length test in test_rust_ffi.jl.
        original = ComplexF64[1+2im, 3-4im, -5+6im]
        data = copy(original)
        factor = 2.5
        ccall((:process_field_inplace, LIB_PATH), Cvoid,
              (Ptr{ComplexF64}, Csize_t, Float64), data, length(data), factor)
        @test data == original .* factor
    end
end
