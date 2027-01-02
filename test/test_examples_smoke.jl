using TestItems

# Exercise the physics portion of ten low-level scripts through the actual
# solver call. Shorten the fibre to 5 mm and omit interactive plotting.
# The last two cover the historical linop-before-assignment and norm_modal
# failures (docs/dev/native-port/portlog-inbox/examples-repair.md).
# test_transmodal_vector_plasma.jl covers the expensive two-component case.
@testitem "Low-level example smoke run" tags=[:examples] begin
    using Amalthea
    import Random
    import Logging: with_logger, NullLogger
    import LinearAlgebra: norm

    const SMOKE_LENGTH = 5e-3
    examples_dir = joinpath(@__DIR__, "..", "examples", "low_level_interface")
    examples = [
        ("basic_modeAvg.jl", "mode-averaged, field-resolved, plasma"),
        ("basic_modeAvg_env.jl", "mode-averaged, envelope"),
        ("basic_modal.jl", "modal, field-resolved, PPT ionisation"),
        ("basic_modal_env.jl", "modal, envelope"),
        (joinpath("gnlse", "simplescg_modeAvg.jl"), "GNLSE (SimpleFibre + Raman)"),
        (joinpath("Raman", "Raman_modeAvg.jl"), "gas Raman response"),
        (joinpath("mixtures", "mixture_modeAvg.jl"), "gas mixture"),
        (joinpath("stepindex", "stepscg_modeAvg.jl"), "step-index fibre"),
        (joinpath("full_modal", "basic_modal_full.jl"),
         "full modal (regression: linop-before-assignment + norm_modal(grid.ω))"),
        (joinpath("polarisation", "modal_nonvector_plasma.jl"),
         "modal, HDF5 output (regression: linop-before-assignment)"),
    ]

    # `using A, PyPlot` -> `using A` (drops PyPlot only); returns `nothing`
    # if PyPlot was the only import (so the statement is skipped entirely).
    function _strip_pyplot_using(e::Expr)
        kept = filter(e.args) do a
            !(a isa Expr && a.head === :(.) && length(a.args) == 1 && a.args[1] === :PyPlot)
        end
        isempty(kept) && return nothing
        return Expr(:using, kept...)
    end

    # Require a direct call. A string, a dead branch or a function definition
    # mentioning the solver must not count as a completed run.
    is_run(e) = e isa Expr && e.head === :call && e.args[1] == :(Amalthea.run)
    function physics_prefix(src, path)
        statements = Meta.parseall(src; filename=path).args
        any(e -> e isa Expr && e.head in (:error, :incomplete), statements) &&
            error("Invalid example syntax in $path")
        idx = findall(is_run, statements)
        length(idx) == 1 || error("Expected one direct solver call in $path")
        return statements[1:only(idx)]
    end

    function run_example(path, dir)
        mod = Module(:ExampleSmoke)
        shortened = false
        for e in physics_prefix(read(path, String), path)
            e isa LineNumberNode && continue
            if e isa Expr && e.head === :using
                e = _strip_pyplot_using(e)
                isnothing(e) && continue
            elseif e isa Expr && e.head === :(=)
                name, rhs = e.args
                if name in (:flength, :L)
                    e = Expr(:(=), name, SMOKE_LENGTH)
                    shortened = true
                elseif rhs isa Expr && rhs.head === :call && rhs.args[1] == :(Output.HDF5Output)
                    # Only the known literal path can be safely redirected.
                    filename = rhs.args[2]
                    filename isa String && basename(filename) == filename ||
                        error("Unexpected HDF5 filename in $path")
                    rhs.args[2] = joinpath(dir, filename)
                end
            end
            is_run(e) && !shortened && error("No length override applied to $path")
            Base.eval(mod, e)
        end
        return mod
    end

    @testset "harness controls" begin
        for src in ("nothing", repr("Amalthea.run()"), "if false; Amalthea.run(); end",
                    "f() = Amalthea.run()", "Amalthea.run(); Amalthea.run()")
            @test_throws "Expected one direct solver call" physics_prefix(src, "control")
        end
        @test_throws "Invalid example syntax" physics_prefix("Amalthea.run(); x = (", "control")
        @test _strip_pyplot_using(:(using Amalthea, PyPlot)) == :(using Amalthea)
        @test isnothing(_strip_pyplot_using(:(using PyPlot)))
        @test allunique(first.(examples))
    end

    # The optional plotting runner walks both example directories. Bound
    # this check to discovery and tiny scripts, independent of GUI packages.
    include(joinpath(examples_dir, "run_all.jl"))
    @testset "Manual runner" begin
        scripts = ExampleRunner.scripts()
        @test issorted(scripts) && allunique(scripts)
        @test joinpath("low_level_interface", "run_all.jl") ∉ scripts
        @test all(joinpath("low_level_interface", name) in scripts for (name, _) in examples)
        @test joinpath("simple_interface", "scan.jl") in scripts
        @testset "Syntax $name" for name in scripts
            source = read(joinpath(ExampleRunner.ROOT, name), String)
            parsed = Meta.parseall(source; filename=name)
            @test !any(e -> e isa Expr && e.head in (:error, :incomplete), parsed.args)
        end
        mktempdir() do root
            @test_throws "No Julia examples" ExampleRunner.run_all(root)
            subdir = mkdir(joinpath(root, "nested"))
            write(joinpath(subdir, "data.csv"), "1,2")
            write(joinpath(subdir, "demo.jl"), """
                @assert isempty(ARGS)
                @assert realpath(pwd()) == realpath(@__DIR__)
                @assert read("data.csv", String) == "1,2"
                write("output.h5", "example")
                write(joinpath(@__DIR__, "data.csv"), "changed")
            """)
            with_logger(NullLogger()) do
                @test ExampleRunner.run_all(root) == 1
            end
            @test read(joinpath(subdir, "data.csv"), String) == "1,2"
            @test !isfile(joinpath(subdir, "output.h5"))
            write(joinpath(root, "a.jl"), "first")
            write(joinpath(root, "z.jl"), "last")
            seen = String[]
            workdirs = String[]
            function fail_edges(path)
                name = basename(path)
                push!(seen, name)
                push!(workdirs, dirname(path))
                name == "demo.jl" || error("failure in $name")
            end
            with_logger(NullLogger()) do
                @test_throws "Failed examples: a.jl, z.jl" ExampleRunner.run_all(root; execute=fail_edges)
            end
            @test seen == ["a.jl", "demo.jl", "z.jl"]
            @test allunique(workdirs) && !any(ispath, workdirs)
        end
    end

    @testset "$label ($relpath)" for (relpath, label) in examples
        path = joinpath(examples_dir, relpath)
        @test isfile(path)
        mktempdir() do dir
            # Task-local seed also covers the GNLSE example's default ShotNoise.
            result = @async begin
                Random.seed!(20261226)
                with_logger(NullLogger()) do
                    run_example(path, dir)
                end
            end
            context = fetch(result)
            output, grid, energy = Base.eval(context, :((output, grid, energy)))
            @test grid.zmax == SMOKE_LENGTH
            @test output["z"] == collect(range(0, SMOKE_LENGTH; length=201))
            field = output["Eω"]
            @test size(field, 1) == length(grid.ω)
            @test size(field, ndims(field)) == 201
            @test all(isfinite, field)
            start = selectdim(field, ndims(field), 1)
            finish = selectdim(field, ndims(field), 201)
            @test norm(start) > 0
            @test norm(finish - start) > 1e-6norm(start)
            @test sum(Processing.energy(grid, start)) ≈ energy rtol=1e-3
            if basename(relpath) == "mixture_modeAvg.jl"
                stats = output["stats"]
                positions = copy(stats["z"])
                steps = length(positions)
                partial = PhysData.density(:Ar, 2.5)
                @test steps > 1 && all(diff(positions) .> 0)
                @test stats["density"] == fill(partial, 2, steps)
                # The example defines this method in a new module at runtime.
                plot_data = Base.eval(context, :mixture_plot_data)
                plotted = Base.invokelatest(plot_data, output)
                @test Plotting.get_modes(plotted) == (false, nothing)
                @test plotted["stats"]["z"] == positions
                @test plotted["stats"]["density"] == fill(2partial, steps)
                @test output["stats"]["density"] == fill(partial, 2, steps)
                # Equal contributions would also pass if just one row were doubled.
                sample = Dict("stats" => Dict{String,Any}("density" => [1 2 5; 3 7 11]),
                              "simulation_type" => output["simulation_type"])
                unequal = Base.invokelatest(plot_data, sample)
                @test unequal["stats"]["density"] == [4, 9, 16]
            elseif basename(relpath) == "modal_nonvector_plasma.jl"
                file = joinpath(dir, "modalnonvector_lin0deg.h5")
                @test isfile(file)
                reader = Output.HDF5Output(file)
                @test reader["z"] == output["z"]
                @test reader["Eω"] == field
            end
        end
    end
end
