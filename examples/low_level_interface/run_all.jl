# Optional full demonstrations, including plotting. From the repository root
# run `julia --project examples/low_level_interface/run_all.jl`.
module ExampleRunner

const ROOT = dirname(@__DIR__)

function scripts(root=ROOT)
    paths = String[]
    for (dir, _, files) in walkdir(root), name in files
        path = joinpath(dir, name)
        endswith(name, ".jl") && !samefile(path, @__FILE__) || continue
        push!(paths, relpath(path, root))
    end
    return sort!(paths)
end

function run_script(path)
    # Keep package settings, plotting state and script globals process-local.
    setup = """
        import Amalthea, Logging
        Amalthea.set_fftw_mode(:estimate)
        Logging.disable_logging(Logging.Info)
        include(popfirst!(ARGS))
        # Headless backends can defer errors in labels and layout until draw.
        let ext = Base.get_extension(Amalthea, :AmaltheaPyPlotExt)
            if !isnothing(ext)
                for number in ext.plt.get_fignums()
                    ext.plt.figure(number).canvas.draw()
                end
            end
        end
    """
    project = dirname(Base.active_project())
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$project -e $setup $path`
    run(Cmd(cmd; dir=dirname(path)))
end

function run_all(root=ROOT; execute=run_script)
    paths = scripts(root)
    isempty(paths) && error("No Julia examples found in $root")
    failures = String[]
    for name in paths
        @info "Running example" name
        try
            mktempdir() do work
                # Isolate both relative output paths and writes beside the
                # script. The PPT comparison reads CSV data next to its file.
                source = joinpath(root, name)
                for file in readdir(dirname(source); join=true)
                    endswith(file, ".csv") && cp(file, joinpath(work, basename(file)))
                end
                execute(cp(source, joinpath(work, basename(source))))
            end
        catch err
            err isa InterruptException && rethrow()
            @error "Example failed" name exception=(err, catch_backtrace())
            push!(failures, name)
        end
    end
    isempty(failures) || error("Failed examples: ", join(failures, ", "))
    return length(paths)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    ExampleRunner.run_all()
end
