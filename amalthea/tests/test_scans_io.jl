using TestItems

@testitem "Julia-Rust Phase 4 Integration (Scans & I/O)" tags=[:rust] begin
    import HDF5
    include("ffi_helpers.jl")

    function with_queue(f, file)
        ptr = ccall((:init_scan_queue, LIB_PATH), Ptr{Cvoid}, (Cstring, Csize_t), file, 3)
        @test ptr != C_NULL
        try
            f(ptr)
        finally
            ccall((:free_scan_queue, LIB_PATH), Cvoid, (Ptr{Cvoid},), ptr)
        end
    end
    checkout(ptr) = ccall((:checkout_next_index, LIB_PATH), Cssize_t, (Ptr{Cvoid},), ptr)
    complete(ptr, i, ok) = ccall((:mark_completed, LIB_PATH), Cint,
                                  (Ptr{Cvoid}, Csize_t, Cint), ptr, i, ok)

    if !isfile(LIB_PATH)
        @test_skip isfile(LIB_PATH)
    else
        # Load Julia's HDF5 dependencies before Rust resolves the same library.
        withenv("AMALTHEA_HDF5_LIB" => HDF5.API.libhdf5) do
            mktempdir() do directory
                file = joinpath(directory, "queue.h5")
                @test checkout(C_NULL) == -1
                @test complete(C_NULL, 0, true) == -1
                with_queue(file) do queue
                    @test checkout(queue) == 0
                    @test checkout(queue) == 1
                    @test complete(queue, 0, true) == 0
                    @test complete(queue, 1, false) == 0
                end
                @test isfile(file)
                @test HDF5.h5read(file, "qdata") == [2, 3, 0]
                # Reopening the queue must preserve prior successes and failures.
                with_queue(file) do queue
                    @test checkout(queue) == 2
                    saved = read(file)
                    @test complete(queue, 3, false) == -1
                    @test complete(queue, typemax(Csize_t), true) == -1
                    @test read(file) == saved
                    mv(file, file * ".saved")
                    @test complete(queue, 2, true) == -2
                    @test complete(queue, 3, true) == -1
                    @test !isfile(file)
                    mv(file * ".saved", file)
                    @test HDF5.h5read(file, "qdata") == [2, 3, 1]
                    @test complete(queue, 2, true) == 0
                    @test checkout(queue) == -1
                    mv(file, file * ".retired")
                    @test complete(queue, 2, false) == -2
                    @test !isfile(file)
                end
                @test HDF5.h5read(file * ".retired", "qdata") == [2, 3, 2]
            end
        end
    end
end
