# Resolve independently of the Julia wrapper, relative to the Cargo crate.
import Libdl
const LIB_PATH = normpath(joinpath(@__DIR__, "..", "target", "release",
                                   (Sys.iswindows() ? "amalthea." : "libamalthea.") * Libdl.dlext))

hardware_path(ptr) = ccall((:get_active_hardware_path, LIB_PATH), Cint, (Ptr{Cvoid},), ptr)
free_engine(ptr) = ccall((:free_simulation_engine, LIB_PATH), Cvoid, (Ptr{Cvoid},), ptr)

function resolved_path(request)
    ptr = ccall((:init_simulation_engine, LIB_PATH), Ptr{Cvoid}, (Cint,), request)
    @test ptr != C_NULL
    try
        return hardware_path(ptr)
    finally
        free_engine(ptr)
    end
end
