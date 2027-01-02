using TestItems

@testitem "Rust FFI" tags=[:rust] begin
    using Amalthea
    include(joinpath(@__DIR__, "..", "amalthea", "tests", "ffi_helpers.jl"))
    @test normpath(RK45._LIBAMALTHEA_RK45) == LIB_PATH
    if !isfile(LIB_PATH)
        @test_skip isfile(LIB_PATH)
    else
        # The length is in complex numbers. Leave sentinels on both sides
        # to catch a wrong offset or twice as many scalars being processed.
        data = ComplexF64[-1+im, 1+2im, 3+4im, -2+3im, 4-5im]
        original = copy(data)
        GC.@preserve data begin
            ptr = pointer(reinterpret(Float64, data), 3)
            @ccall LIB_PATH.process_field_inplace(ptr::Ptr{Float64}, 0::Csize_t, -1.0::Float64)::Cvoid
            @test data == original
            @ccall LIB_PATH.process_field_inplace(ptr::Ptr{Float64}, 2::Csize_t, 2.0::Float64)::Cvoid
        end
        original[2:3] .*= 2
        @test data == original
    end
end
