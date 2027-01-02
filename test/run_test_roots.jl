import Test
import TestItemRunner

# TestItemRunner reads and parses every Julia file under its starting
# directory before it applies the item filter. Start at the maintained
# roots so temporary files and unrelated checkouts cannot affect discovery.
const TEST_ROOTS = [
    replace(normpath(line), '\\' => '/')
    for line in strip.(readlines(joinpath(@__DIR__, "test_roots.txt")))
    if !isempty(line) && !startswith(line, "#")
]

function run_test_roots(select)
    # Keep a single summary with a stable name for the worker scheduler.
    Test.@testset "Package" begin
        for name in TEST_ROOTS
            root = normpath(joinpath(@__DIR__, "..", name))
            isdir(root) || error("Missing test root: $root")
            TestItemRunner.run_tests(root; filter=select)
        end
    end
end
