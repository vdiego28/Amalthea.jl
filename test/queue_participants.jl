import SHA

function default_queue_path(name)
    digest = bytes2hex(SHA.sha256(name))[1:16]
    return joinpath(Utils.cachedir(), "qfile_$digest.h5")
end

# These callbacks run in Main on processes that do not load the test module.
# Splice the wait into the callback and check the process IDs in the parent.
function first_claim_barrier(dir, count, name)
    queue = default_queue_path(name)
    markers = mkdir(joinpath(dir, "workers"))
    quote
        let marker = joinpath($markers, string(getpid()))
            if !isfile(marker)
                isfile($queue) || error("Queue missing during callback")
                touch(marker)
                # Keep the first claim open until every worker owns a distinct point.
                timedwait(() -> length(readdir($markers)) >= $count, 180.0) == :ok ||
                    error("Timed out waiting for queue workers to claim their first points")
            end
        end
    end
end

function check_queue_workers(dir, count, name)
    participants = readdir(joinpath(dir, "workers"))
    @test length(participants) == count
    @test string(getpid()) ∉ participants
    queue = default_queue_path(name)
    @test !ispath(queue)
    @test !ispath(queue * "_lock")
end
