#!/usr/bin/env julia

using Amalthea
import Logging: NullLogger, with_logger
import Distributed

length(ARGS) == 2 || error("usage: apple_quick_aux.jl modal|scan OUTPUT_JSON")
kind, output_path = ARGS
# Scan interprets any remaining process arguments as its own execution options.
empty!(ARGS)
Amalthea.set_fftw_mode(:estimate)
Amalthea.set_fftw_threads(1)

json_string(s) = "\"" * replace(string(s), "\\" => "\\\\", "\"" => "\\\"") * "\""
function write_json(path, pairs)
    mkpath(dirname(path))
    open(path, "w") do io
        write(io, "{\n" * join(("  \"$k\": $v" for (k, v) in pairs), ",\n") * "\n}\n")
    end
end

if kind == "modal"
    a = 40e-6; gas = :Ar; pressure = 1.0; λ0 = 800e-9
    grid = Grid.RealGrid(1e-3, λ0, (400e-9, 2000e-9), 0.2e-12)
    modes = (Capillary.MarcatiliMode(a, gas, pressure; m=1),
             Capillary.MarcatiliMode(a, gas, pressure; m=2))
    density = PhysData.density(gas, pressure)
    densityfun(z) = density
    responses = (Nonlinear.Kerr_field(PhysData.γ3_gas(gas)),)
    input = Fields.GaussField(λ0=λ0, τfwhm=25e-15, energy=2e-7)
    Eω, transform, _ = withenv("AMALTHEA_USE_RUST_NATIVE" => "0") do
        with_logger(NullLogger()) do
            Amalthea.setup(grid, densityfun, responses, input, modes, :y; mfcn=128)
        end
    end
    xs = reshape(collect(range(0.08a, 0.92a; length=65)), 1, :)
    reference = fill(NaN, 2length(Eω), size(xs, 2))
    threaded = copy(reference)
    use_threads = Threads.nthreads() > 1
    @assert transform.modal_threaded == use_threads
    @assert length(transform.modal_scratch) == (use_threads ? Threads.nthreads() : 0)
    NonlinearRHS.reset!(transform, Eω, 0.0)
    transform.modal_threaded = false
    NonlinearRHS.pointcalc!(reference, xs, transform)
    NonlinearRHS.reset!(transform, Eω, 0.0)
    @assert all(isfinite, reference) && all(col -> any(!iszero, col), eachcol(reference))
    transform.modal_threaded = use_threads
    NonlinearRHS.pointcalc!(threaded, xs, transform)
    @assert threaded == reference && transform.ncalls == size(xs, 2)
    GC.gc()
    times = map(1:5) do _
        fill!(threaded, NaN)
        duration = @elapsed begin
            NonlinearRHS.reset!(transform, Eω, 0.0)
            NonlinearRHS.pointcalc!(threaded, xs, transform)
        end
        @assert threaded == reference && transform.ncalls == size(xs, 2)
        duration
    end
    write_json(output_path, [
        "kind" => json_string(kind),
        "threads" => string(Threads.nthreads()),
        "threaded_enabled" => string(transform.modal_threaded),
        "exact" => string(threaded == reference),
        "elapsed_seconds" => repr(sum(times) / length(times)),
        "points" => string(size(xs, 2)),
    ])
elseif kind == "scan"
    before = sort(Distributed.workers())
    mktempdir() do root
        dir = mkdir(joinpath(root, "markers"))
        queuefile = joinpath(root, "queue.h5")
        executor = Scans.QueueExec(; nproc=2, threads_per_worker=1, queuefile)
        scan = Scan("apple_quick_scan", executor; value=11:18)
        elapsed = @elapsed Main.eval(quote
            Amalthea.Scans.runscan($scan) do scanidx, value
                # A filename based on the index would hide duplicate work.
                write(tempname($dir; cleanup=false), string(scanidx, ",", value, ",", Threads.nthreads()))
            end
        end)
        rows = [parse.(Int, split(read(path, String), ",")) for path in readdir(dir; join=true)]
        exact_once = sort([(r[1], r[2]) for r in rows]) == collect(enumerate(11:18))
        worker_threads_ok = !isempty(rows) && all(r -> r[3] == 1, rows)
        cleanup_ok = sort(Distributed.workers()) == before && readdir(root) == ["markers"]
        write_json(output_path, [
            "kind" => json_string(kind),
            "elapsed_seconds" => repr(elapsed),
            "exact_once" => string(exact_once),
            "worker_threads_ok" => string(worker_threads_ok),
            "cleanup_ok" => string(cleanup_ok),
        ])
        @assert exact_once && worker_threads_ok && cleanup_ok
    end
else
    error("unknown kind $kind")
end

println(output_path)
