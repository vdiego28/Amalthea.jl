using TestItems

@testitem "Maintained test coverage and scheduler manifests agree" tags=[:rust] begin
    import Test
    import Test: @test, @testset, @test_throws
    import TestItemRunner
    include("worker_inventory.jl")

    repo_root = normpath(joinpath(@__DIR__, ".."))
    roots = [
        normpath(joinpath(repo_root, line))
        for line in strip.(readlines(joinpath(@__DIR__, "test_roots.txt")))
        if !isempty(line) && !startswith(line, "#")
    ]
    groups = Set(
        line
        for line in strip.(readlines(joinpath(@__DIR__, "test_groups.txt")))
        if !isempty(line) && !startswith(line, "#")
    )

    function manifest_name(path)
        dirname(path) == (@__DIR__) && return basename(path)
        replace(relpath(path, repo_root), '\\' => '/')
    end

    output_lines(output) = filter(!isempty, readlines(IOBuffer(output)))
    @test output_lines("first\r\nsecond\r\n") == ["first", "second"]

    @testset "Worker inventory" begin
        function node(name, children...)
            ts = Test.DefaultTestSet(name)
            for child in children
                Test.record(ts, child)
            end
            return ts
        end
        # Earlier runners used relative file names. Newer ones group
        # siblings and collapse directories with only one child.
        skip = Test.Broken(:skipped, :optional)
        item() = node("shared", Test.Pass(:test, :satisfied, nothing, true),
                      node("nested/path", skip),
                      node("nested/path", Test.Broken(:test, :known)))
        dirs = ["test", "amalthea/tests"]
        package(children...) = node("Package", node("Package", children...),
                                    node("Package", node("a.jl", item())))
        flat = package(node(raw"group\a.jl", item()), node("group/b.jl", item()))
        grouped = package(node("group", node("a.jl", item()), node("b.jl", item())))
        files = ["test/group/a.jl", "test/group/b.jl", "amalthea/tests/a.jl"]
        selected = Set((f, "shared") for f in files)
        expected = [(String[], 0, 0, 0)]
        for f in files
            push!(expected, ([f], 0, 0, 0), ([f, "shared"], 1, 0, 0),
                  ([f, "shared", "nested/path"], 0, 1, 0),
                  ([f, "shared", "nested/path"], 0, 0, 1))
        end
        for tree in (flat, grouped)
            rows = worker_inventory(tree, dirs, selected)
            @test [(r["path"], r["passed"], r["skipped"], r["broken"]) for r in rows] ==
                expected
        end
        missing = union(selected, [(first(files), "missing")])
        @test_throws ArgumentError worker_inventory(grouped, dirs, missing)
        repeated = package(node("group/a.jl", item(), item()), node("group/b.jl", item()))
        @test_throws ArgumentError worker_inventory(repeated, dirs, selected)
        for extra in (node("other"), node("group", skip))
            tree = package(node("group/a.jl", item()), node("group/b.jl", item()), extra)
            @test_throws ArgumentError worker_inventory(tree, dirs, selected)
        end
        @test_throws ArgumentError worker_inventory(flat, [dirs; "absent"], selected)
    end

    # Use the serial runner's syntax-aware detector as the oracle. Returning
    # false collects metadata without executing tests recursively.
    declarations = Dict{String,Vector{Tuple{String,Set{String}}}}()
    for root in roots
        function collect_item(ti)
            path = manifest_name(ti.filename)
            entries = get!(declarations, path) do
                Tuple{String,Set{String}}[]
            end
            push!(entries, (ti.name, Set(String.(ti.tags))))
            return false
        end
        TestItemRunner.run_tests(root; filter=collect_item)
    end

    discovery = joinpath(@__DIR__, "parallel_group_tests.py")
    for (path, items) in declarations
        @test allunique(first.(items))
        for (name, tags) in items
            @testset "$path::$name has a maintained group" begin
                @test length(intersect(tags, groups)) == 1
            end
        end
    end

    for group in groups
        expected = Set{String}()
        for (path, items) in declarations
            matches = [name for (name, tags) in items if group in tags]
            if length(matches) == 1
                push!(expected, path)
            else
                union!(expected, ("$path::$name" for name in matches))
            end
        end

        output = read(`python3 $discovery --group $group --list-items`, String)
        scheduled = output_lines(output)
        @testset "$group discovery parity" begin
            @test !isempty(scheduled)
            @test allunique(scheduled)
            @test Set(scheduled) == expected
            if group == "rust"
                @test "amalthea/tests/test_gpu_cuda.jl" in scheduled
            end
        end

        timings_path = joinpath(@__DIR__, "$(group)_test_timings.txt")
        timing_keys = if isfile(timings_path)
            Set(
                first(rsplit(line; limit=2))
                for line in strip.(readlines(timings_path))
                if !isempty(line) && !startswith(line, "#")
            )
        else
            Set{String}()
        end
        @testset "$group timing coverage" begin
            for item in scheduled
                @test item in timing_keys || first(split(item, "::"; limit=2)) in timing_keys
            end
        end
    end

    workflow = read(joinpath(repo_root, ".github", "workflows", "run_tests.yml"), String)
    workflow_groups = Set(
        replace(m.captures[1], '-' => '_')
        for m in eachmatch(r"(?m)^\s+group:\s*([A-Za-z0-9_-]+)\s*$", workflow)
    )
    @test groups ⊆ workflow_groups
end
