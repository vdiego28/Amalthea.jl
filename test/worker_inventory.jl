# TestItemRunner has used both relative filenames and nested directory
# testsets. Rebuild paths only as far as the file. The remaining test
# descriptions can contain slashes, repeat or include arbitrary text.
function worker_inventory(package, roots, selected)
    files = Set(first.(selected))
    pending = copy(selected)
    rows = Dict[]

    function record_set(ts::Test.DefaultTestSet, path)
        skipped = count(x -> x isa Test.Broken && x.test_type == :skipped, ts.results)
        broken = count(x -> x isa Test.Broken, ts.results) - skipped
        push!(rows, Dict("path" => path, "passed" => ts.n_passed,
                         "skipped" => skipped, "broken" => broken))
    end

    function visit_set(ts, path)
        if length(path) == 2
            key = (path[1], path[2])
            key in pending || throw(ArgumentError("Unexpected or repeated test item: $key"))
            delete!(pending, key)
        end
        record_set(ts, path)
        for child in ts.results
            child isa Test.AbstractTestSet && visit_set(child, [path; child.description])
        end
    end

    function visit_directory(ts, dir)
        iszero(ts.n_passed) && all(x -> x isa Test.AbstractTestSet, ts.results) ||
            throw(ArgumentError("Direct test results in directory: $dir"))
        for child in ts.results
            path = dir * "/" * replace(child.description, '\\' => '/')
            if path in files
                visit_set(child, [path])
            elseif any(startswith(path * "/"), files)
                visit_directory(child, path)
            else
                throw(ArgumentError("Unexpected test path: $path"))
            end
        end
    end

    # Even roots with no matching items contribute an empty testset.
    length(package.results) == length(roots) ||
        throw(ArgumentError("Expected one testset per root"))
    record_set(package, String[])
    for (dir, ts) in zip(roots, package.results)
        visit_directory(ts, dir)
    end
    isempty(pending) || throw(ArgumentError("Missing test results: $pending"))
    return rows
end
