using TestItems

@testitem "Scans" tags=[:io] begin
    using Amalthea
    using Distributed
    import HDF5
    include("queue_participants.jl")

    @testset "Chunking" begin
        @test Scans.chunks(Int[], 3) == [Int[], Int[], Int[]]
        for len in 5:11:896, n in 1:24
            x = collect(1:len)
            @test Scans.chunks(x, n) == [x[i:n:end] for i in 1:n]
        end
    end

    # runscan catches callback exceptions. Check observed results outside it.
    function run_pairs(scan)
        seen = Tuple{Int,Int}[]
        runscan(scan) do idx, value
            push!(seen, (idx, value))
        end
        return seen
    end
    cases = ((["-l"], Scans.LocalExec, 1:10),
             (["-r", "1:6"], Scans.RangeExec, 1:6),
             (["-b", "2,1"], Scans.BatchExec, 1:2:9),
             (["-q"], Scans.QueueExec, 1:10))
    saved_args = copy(ARGS)
    try
        @testset "Scanning $args" for (args, exec, indices) in cases
            append!(empty!(ARGS), args)
            scan = Scan("scantest_cmdlineargs_$(getpid())"; var=10:10:100)
            @test scan.exec isa exec
            @test run_pairs(scan) == [(i, 10i) for i in indices]
        end
        @testset "command-line args overwrite" begin
            append!(empty!(ARGS), ["--range", "1:4"])
            scan = Scan("overwrite", Scans.LocalExec(); var=10:10:100)
            @test scan.exec isa Scans.RangeExec
            @test run_pairs(scan) == [(i, 10i) for i in 1:4]
        end
    finally
        append!(empty!(ARGS), saved_args)
    end

    @testset "RangeExec preserves global scan indices" begin
        scan = Scan("scantest_range_indices", Scans.RangeExec(3:4); var=10:10:50)
        seen = runscan(scan) do scanidx, vi
            (scanidx, vi)
        end
        @test seen == [(3, 30), (4, 40)]
    end

    @testset "scansave" begin
        mktempdir() do dir
            cd(dir) do
                scan = Scan("scantest_scansave", Scans.LocalExec())
                x, y = collect(1:8), collect(1:6)
                addvariable!(scan, :x, x)
                addvariable!(scan, :y, y)
                written = runscan(scan) do idx, xi, yi
                    n = xi * yi
                    stats = Dict("energy" => fill(Float64(n), n),
                                 "energym" => fill(Float64(n), 2, n))
                    Output.@scansave(scan, idx, Eω=[n, xi^2, yi^2], stats=stats, keyword=[xi, yi])
                    return idx
                end
                @test written == 1:length(scan)
                HDF5.h5open("scantest_scansave_collected.h5", "r") do file
                    @test read(file["scanvariables/x"]) == x
                    @test read(file["scanvariables/y"]) == y
                    @test read(file["scanorder"]) == ["x", "y"]
                    data, stats = read(file["Eω"]), read(file["stats"])
                    @test size(data) == (3, 8, 6)
                    @test size(stats["energy"]) == (48, 8, 6)
                    @test size(stats["energym"]) == (2, 48, 8, 6)
                    @testset "x=$i, y=$j" for i in x, j in y
                        n = i*j
                        @test data[:, i, j] == [n, i^2, j^2]
                        @test stats["valid_length"][i, j] == n
                        @test stats["energy"][1:n, i, j] == fill(n, n)
                        @test all(isnan, stats["energy"][n+1:end, i, j])
                        @test stats["energym"][:, 1:n, i, j] == fill(n, 2, n)
                        @test all(isnan, stats["energym"][:, n+1:end, i, j])
                        @test file["keyword"][:, i, j] == [i, j]
                    end
                    this = @__FILE__
                    @test read(file["script"]) == this * "\n" * read(this, String)
                end
            end
        end
    end

    @testset "ScanHDF5Output" begin
        mktempdir() do dir
            cd(dir) do
                var1, var2 = collect(1:5), collect(1:3)
                scan = Scan("scantest_hdf5output", Scans.LocalExec(); var1, var2)
                positions = collect(range(0, 1; length=10))
                files = runscan(scan) do idx, a, b
                    out = Output.@ScanHDF5Output(scan, idx, 0, 1, length(positions))
                    for z in positions
                        out([a, b], z, 0.1, t -> [a+t, b-t])
                    end
                    return out.fpath
                end
                @test files == readdir() == [makefilename(scan, i) for i in 1:15]
                for (i, (a, b)) in enumerate(Iterators.product(var1, var2))
                    out = Output.HDF5Output(files[i])
                    meta = out["meta"]
                    @test meta["scanarrays"] == Dict("var1" => var1, "var2" => var2)
                    @test meta["scanvars"] == Dict("var1" => a, "var2" => b)
                    @test meta["scanshape"] == [5, 3]
                    @test meta["scanorder"] == ["var1", "var2"]
                    @test meta["scanidx"] == i
                    @test out["Eω"] == permutedims(hcat(a .+ positions, b .- positions))
                end
                z, v1, v2, ids = Processing.scanproc() do output
                    meta = output["meta"]
                    output["z"], meta["scanarrays"]["var1"], meta["scanarrays"]["var2"], meta["scanidx"]
                end
                @test ids == reshape(1:15, 5, 3)
                @test v1 == repeat(var1, 1, 5, 3)
                @test v2 == repeat(var2, 1, 5, 3)
                @test z == repeat(positions, 1, 5, 3)
            end
        end
    end

    if !haskey(ENV, "GITHUB_ACTIONS")
        energies = collect(range(5e-6, 20e-6; length=16))
        before = sort(workers())
        @testset "multi-process queue scan (fail at $fail_at)" for fail_at in (0, 16)
            name = "scantest_queue_$(getpid())_$fail_at"
            scan = Scan(name, Scans.QueueExec(); energy=energies)
            ps = addprocs(2)
            try
                for p in ps
                    remotecall_fetch(Core.eval, p, Main, :(using Amalthea))
                end
                mktempdir() do dir
                    barrier = first_claim_barrier(dir, 2, name)
                    expr = quote
                        let completed = Int[], attempted = Int[]
                            runscan($scan) do idx, energy
                                push!(attempted, idx)
                                $barrier
                                prop_capillary(125e-6, 3, :He, 0.8; λ0=800e-9, τfwhm=10e-15,
                                               energy, trange=400e-15, λlims=(200e-9, 4e-6), shotnoise=false)
                                idx == $fail_at && error("intentional scan failure")
                                push!(completed, idx)
                            end
                            (attempted, completed)
                        end
                    end
                    futures = [remotecall(Core.eval, p, Main, expr) for p in ps]
                    results = fetch.(futures)
                    @test all(r -> !isempty(r[2]), results)
                    @test sort(vcat(first.(results)...)) == eachindex(energies)
                    @test sort(vcat(last.(results)...)) == setdiff(eachindex(energies), [fail_at])
                    check_queue_workers(dir, 2, name)
                end
            finally
                rmprocs(ps)
            end
            @test sort(workers()) == before
        end

        # Repeat in this session to catch stale workers or queue state after teardown.
        Core.eval(Main, :(using Amalthea, Distributed))
        @testset "multi-process queue scan via exec, run $iteration" for iteration in 1:2
            scan = Scan("scantest_queue_exec_$(getpid())", Scans.QueueExec(4); energy=energies)
            mktempdir() do tmp
                dir = mkdir(joinpath(tmp, "output"))
                barrier = first_claim_barrier(tmp, 4, scan.name)
                Main.eval(quote
                    runscan($scan) do idx, energy
                        $barrier
                        file = joinpath($dir, makefilename($scan, idx))
                        prop_capillary(125e-6, 3, :He, 0.8; λ0=800e-9, τfwhm=10e-15, energy,
                                       trange=400e-15, λlims=(200e-9, 4e-6), shotnoise=false,
                                       filepath=file)
                        write(tempname($dir; cleanup=false), string(idx))
                    end
                end)
                check_queue_workers(tmp, 4, scan.name)
                files = readdir(dir)
                @test filter(f -> endswith(f, ".h5"), files) == [makefilename(scan, i) for i in 1:16]
                markers = [parse(Int, read(joinpath(dir, f), String)) for f in files if !endswith(f, ".h5")]
                @test sort(markers) == eachindex(energies)
            end
            @test sort(workers()) == before
        end
    else
        @test_skip "local two-worker and repeated four-worker scan lifecycle"
    end

    @testset "ScanHDF5Output filename $filename" for filename in (nothing, "newname")
        energies = collect(range(5e-6, 10e-6; length=4))
        scan = Scan("scantest_autofilename", Scans.LocalExec(); energy=energies)
        mktempdir() do dir
            kwargs = isnothing(filename) ? (;) : (; filename)
            written = runscan(scan) do scanidx, energy
                prop_capillary(125e-6, 3, :He, 0.8; λ0=800e-9, τfwhm=10e-15, energy,
                               trange=400e-15, λlims=(200e-9, 4e-6), shotnoise=false,
                               filepath=dir, scan, scanidx, kwargs...)
                return scanidx
            end
            @test written == eachindex(energies)
            prefix = something(filename, scan.name)
            @test readdir(dir) == [prefix * "_0000$i.h5" for i in eachindex(energies)]
        end
    end
end
