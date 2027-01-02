import Logging: @info
include("run_test_roots.jl")

include(joinpath(@__DIR__, "load_package.jl"))
import Amalthea: set_fftw_mode, set_fftw_threads
set_fftw_mode(:estimate)

# On Windows and macOS, FFTW's internal thread pool is unstable when Julia
# uses many threads simultaneously. Windows produced
# EXCEPTION_ACCESS_VIOLATION in libfftw3-3.dll; macOS 26 arm64 intermittently
# produced SIGBUS in test_rk45.jl's plain-Julia solve even with fresh,
# host-local wisdom (BACKLOG item 11 / native-port/PLANS.md §7.2). Keep Julia
# threads enabled for threaded coverage, but restrict FFTW itself to one.
if Sys.iswindows() || Sys.isapple()
    set_fftw_threads(1)
end

group = get(ENV, "LUNA_TEST_GROUP", "All")
@info "Running test group: $group"

# Disable strict HDF5 file locking ONLY on Windows runners
if Sys.iswindows()
    ENV["HDF5_USE_FILE_LOCKING"] = "FALSE"
end

const _matched = Ref(false)
const _tag = Symbol(replace(group, "-" => "_"))
function _selected(ti)
    group == "All" || _tag in ti.tags || return false
    _matched[] = true
    return true
end
run_test_roots(_selected)
_matched[] || error("No test items matched group $group")
