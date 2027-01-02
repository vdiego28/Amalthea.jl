include("run_test_roots.jl")
include(joinpath(@__DIR__, "load_package.jl"))
import Amalthea: set_fftw_mode, set_fftw_threads

# The parallel scheduler passes the selection through ENV because
# Scans.Scan() interprets the Julia process's ARGS as scan options.
set_fftw_mode(:estimate)
if Sys.iswindows() || Sys.isapple()
    set_fftw_threads(1)
end
if Sys.iswindows()
    ENV["HDF5_USE_FILE_LOCKING"] = "FALSE"
end

tag_sym = Symbol(ENV["LUNA_BUCKET_TAG"])
target_specs = filter(!isempty, split(
    get(ENV, "LUNA_BUCKET_ITEMS", get(ENV, "LUNA_BUCKET_FILES", "")),
    "\n",
))

# Resolve the checkout-relative manifest names emitted by
# `parallel_group_tests.py`. Historical entries for files directly under
# `test/` remain basenames; secondary/nested roots use repository-relative
# names so cross-root filename collisions cannot alias.
const THIS_TEST_DIR = @__DIR__
const REPO_ROOT = normpath(joinpath(THIS_TEST_DIR, ".."))
target_path(name) = normpath(abspath(joinpath(
    occursin('/', name) || occursin('\\', name) ? REPO_ROOT : THIS_TEST_DIR,
    name,
)))

const TARGET_FILES = Set{String}()
const TARGET_ITEMS = Set{Tuple{String,String}}()
isempty(target_specs) && error("No test items requested for $tag_sym")
allunique(target_specs) || error("Duplicate test selection for $tag_sym")
for spec in target_specs
    parts = split(spec, "::"; limit=2)
    path = target_path(parts[1])
    if length(parts) == 1
        push!(TARGET_FILES, path)
    else
        push!(TARGET_ITEMS, (path, parts[2]))
    end
end

const UNMATCHED_FILES = copy(TARGET_FILES)
const UNMATCHED_ITEMS = copy(TARGET_ITEMS)
const SELECTED_ITEMS = Set{Tuple{String,String}}()
function is_target(ti)
    path = normpath(abspath(String(ti.filename)))
    key = (path, String(ti.name))
    path in TARGET_FILES || key in TARGET_ITEMS || return false
    delete!(UNMATCHED_FILES, path)
    delete!(UNMATCHED_ITEMS, key)
    push!(SELECTED_ITEMS, (replace(relpath(path, REPO_ROOT), '\\' => '/'), key[2]))
    return true
end

report_directory = get(ENV, "AMALTHEA_TEST_REPORT_DIR", "")
selected(ti) = tag_sym in ti.tags && is_target(ti)
results = run_test_roots(selected)

if !isempty(UNMATCHED_FILES) || !isempty(UNMATCHED_ITEMS)
    error("Unmatched test selections for $tag_sym: $UNMATCHED_FILES $UNMATCHED_ITEMS")
end

# Optional inventory for audits. Capture each set's own assertions exactly
# once, including nested testsets generated at runtime. A process owns its file.
if !isempty(report_directory)
    import TOML

    include("worker_inventory.jl")
    rows = worker_inventory(results, TEST_ROOTS, SELECTED_ITEMS)
    report_dir = mkpath(report_directory)
    report_path, report_io = mktemp(report_dir; cleanup=false)
    try
        TOML.print(report_io, Dict("group" => String(tag_sym), "sets" => rows))
    finally
        close(report_io)
    end
    @info "Wrote test-set inventory" report_path
end
