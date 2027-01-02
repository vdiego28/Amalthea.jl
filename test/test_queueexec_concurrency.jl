using TestItems

@testitem "QueueExec topology, exact-once execution, and cleanup" tags=[:io] begin
    import Test: @test, @testset, @test_throws
    using Amalthea
    using Distributed
    import HDF5
    include("queue_participants.jl")
    Core.eval(Main, :(using Amalthea))

    @test Scans.QueueExec().threads_per_worker == 1
    @test Scans.QueueExec(2, "queue.h5").threads_per_worker == 1
    @test Scans.QueueExec(2, "queue.h5"; threads_per_worker=3).threads_per_worker == 3
    @test_throws ArgumentError Scans.QueueExec(threads_per_worker=0)

    @testset "Queue state records a failed callback and continues" begin
        mktempdir() do dir
            queuefile = joinpath(dir, "queue.h5")
            scan = Scan("state", Scans.QueueExec(; queuefile); value=10:10:30)
            snapshots = Vector{Int}[]
            runscan(scan) do idx, value
                push!(snapshots, HDF5.h5read(queuefile, "qdata"))
                idx == 2 && error("intentional queue state failure")
            end
            @test snapshots == [[1, 0, 0], [2, 1, 0], [2, 3, 1]]
            @test isempty(readdir(dir))
        end
    end

    @testset "Loss of a claimed queue is reported" begin
        mktempdir() do dir
            queuefile = joinpath(dir, "active.h5")
            scan = Scan("lost", Scans.QueueExec(; queuefile); value=1:2)
            @test_throws "Lost active scan queue" runscan(scan) do idx, value
                mv(queuefile, queuefile * ".saved")
            end
            @test HDF5.h5read(queuefile * ".saved", "qdata") == [1, 0]
            @test !isfile(queuefile)
        end
    end

    has_native = isfile(Amalthea.RK45._LIBAMALTHEA_RK45)
    if !has_native
        @test_skip "Concurrent native steps require the checkout library"
    end
    before = sort(workers())
    mktempdir() do dir
        function run_small(name, subdir; threads=1, fail_at=0)
            attempts = mkpath(joinpath(subdir, "attempts"))
            finished = mkpath(joinpath(subdir, "finished"))
            barrier = first_claim_barrier(subdir, 2, name)
            scan = Scan(name, Scans.QueueExec(nproc=2, threads_per_worker=threads); value=1:8)
            Main.eval(quote
                Amalthea.Scans.runscan($scan) do scanidx, value
                    # Unique files expose retries even when the same worker runs twice.
                    payload = join((scanidx, value, Threads.nthreads(),
                                    FFTW.get_num_threads(), Amalthea.settings["fftw_threads"]), ":")
                    write(tempname($attempts; cleanup=false), payload)
                    scanidx == $fail_at && error("intentional QueueExec test failure")
                    # Hold a live handle on each process before either takes its first step.
                    if $has_native
                        linop = zeros(ComplexF64, 16)
                        field = fill(ComplexF64(1, -0.25), 16)
                        stepper = Amalthea.RK45.RustNativeStepper(linop, field, 0.0, 1e-3)
                    end
                    $barrier
                    if $has_native
                        Amalthea.RK45.step!(stepper) || error("unexpected rejected step")
                        stepper.tn == 1e-3 || error("wrong step endpoint")
                        all(==(ComplexF64(1, -0.25)), stepper.yn) || error("field changed")
                    end
                    write(tempname($finished; cleanup=false), payload)
                end
            end)
        end

        name_a = "queue_concurrent_a_$(getpid())"
        name_b = "queue_concurrent_b_$(getpid())"
        @sync begin
            @async run_small(name_a, joinpath(dir, "a"))
            @async run_small(name_b, joinpath(dir, "b"); threads=2)
        end
        fail_name = "queue_failure_$(getpid())"
        run_small(fail_name, joinpath(dir, "failure"); fail_at=3)
        for (sub, threads, name) in (("a", 1, name_a), ("b", 2, name_b), ("failure", 1, fail_name))
            check_queue_workers(joinpath(dir, sub), 2, name)
            records(kind) = sort(read.(readdir(joinpath(dir, sub, kind); join=true), String))
            expected = ["$i:$i:$threads:$threads:$threads" for i in 1:8]
            @test records("attempts") == expected
            @test records("finished") == (sub == "failure" ? deleteat!(expected, 3) : expected)
        end
    end
    @test sort(workers()) == before
end
