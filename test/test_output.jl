using TestItems

@testitem "Output" tags=[:io] begin
import Test: @test, @testset, @test_throws, @test_logs
using Amalthea
import Amalthea: Output, Processing, Utils
import HDF5
using EllipsisNotation
import LinearAlgebra: norm

@testset "Source snapshot" begin
    root = Utils.srcdir()
    expected = join("\n#========$name========#\n\n" * read(joinpath(dir, name), String)
                    for dir in (root, dirname(root)) for name in readdir(dir)
                    if isfile(joinpath(dir, name)) && last(split(name, ".")) in ("md", "jl", "txt", "toml"))
    @test endswith(Utils.sourcecode(commit="test-revision"), expected)
    @test occursin("\ngit commit: test-revision\n", Utils.sourcecode(commit="test-revision"))
end

@testset "$backend" for backend in (:HDF5, :Memory)
    mktempdir() do dir
        path = joinpath(dir, "sub", "test.h5")
        times = collect(0.0:10.0)
        statsfun(y, t, dt) = Dict("stat" => t, "stat2d" => [t, -t])
        args = (first(times), last(times), length(times), statsfun)
        out = backend == :HDF5 ?
            Output.HDF5Output(path, args...; yname="y", tname="t") :
            Output.MemoryOutput(args...; yname="y", tname="t")
        ω = collect(1.0:1024.0)
        commit = Utils.git_commit()
        out(Dict("ω" => -ω, "git_commit" => commit))
        out(Dict("meta1" => 100, "meta2" => "src"); meta=true)
        base = reshape(collect(1.0:8192.0), 1024, 4, 2)
        y(t) = complex.(base .+ t, base .- t)
        for t in times
            out(y(t), t, 1.0, y)
        end
        @test out["ω"] == -ω
        if backend == :Memory
            @test_throws "already present" out(Dict("ω" => ω))
            @test out["ω"] == -ω
        end
        @test out(Dict("ω" => ω); force=true) === nothing
        data = backend == :Memory ? out.data : HDF5.h5open(read, path)
        @test data["t"] == times
        @test data["y"] == cat(y.(times)...; dims=4)
        @test data["ω"] == ω
        @test data["git_commit"] == commit
        @test data["stats"]["stat"] == times
        @test data["stats"]["stat2d"] == permutedims(hcat(times, -times))
        @test data["meta"]["git_commit"] == commit
        # The generation timestamp is the only line allowed to vary.
        @test split(Utils.sourcecode(), '\n')[2:end] ==
              split(data["meta"]["sourcecode"], '\n')[2:end]
        @test data["meta"]["meta1"] == 100
        @test data["meta"]["meta2"] == "src"
        @test out["stats", "stat"] == times
        @test out["y"] == data["y"]
        @test out["meta"]["meta1"] == 100
    end
end

@testset "HDF5 duplicate policy" begin
    mktempdir() do dir
        path = joinpath(dir, "duplicates.h5")
        out = Output.HDF5Output(path, 0, 1, 3)
        out("x", 7)
        out("x", [1, 2]; group="inner", meta=true)
        out(Dict("sibling" => "keep"); group="inner", meta=true)
        before = read(path)
        @test_logs (:warn, r"Dataset x exists") out("x", 42)
        @test read(path) == before
        @test_logs (:warn, r"meta/inner/x exists") out(
            Dict("x" => [3, 4], "extra" => 6); group="inner", meta=true)
        @test read(path) == before
        @test_throws ArgumentError out("inner", 0; meta=true, force=true)
        @test_throws ArgumentError out("child", 0; group="x", force=true)
        @test read(path) == before
        out("x", "new value"; group="inner", meta=true, force=true)
        @test out["x"] == 7
        out(Dict("x" => trues(2, 3)); force=true)
        @test out["x"] == trues(2, 3)
        @test out["meta"]["inner"] == Dict("x" => "new value", "sibling" => "keep")
    end
end

@testset "Native-point save conditions" begin
    y = ComplexF64[1]
    yfun(t) = ComplexF64[t]

    always_out = Output.MemoryOutput(Output.always, "y", "t")
    for t in 0.0:2.0
        always_out(y, t, 1.0, yfun)
    end
    @test always_out.saved == 3
    @test always_out["t"] == [0.0, 1.0, 2.0]
    @test always_out["y"] == hcat(yfun.(always_out["t"])...)

    nth_out = Output.MemoryOutput(Output.every_nth(2), "y", "t")
    for t in 0.0:4.0
        nth_out(y, t, 1.0, yfun)
    end
    @test nth_out.saved == 3
    @test nth_out["t"] == [0.0, 2.0, 4.0]
    @test nth_out["y"] == hcat(yfun.(nth_out["t"])...)

    grid_out = Output.MemoryOutput(0.0, 1.0, 3)
    grid_out(y, 1.0, 1.0, yfun)
    @test grid_out.saved == 3
    @test grid_out["z"] == [0.0, 0.5, 1.0]
    @test grid_out["Eω"] == hcat(yfun.(grid_out["z"])...)

    custom_cond(y, t, dt, saved) = (saved < 3, Float64(saved))
    custom_out = Output.MemoryOutput(custom_cond, "y", "t")
    custom_out(y, 1.0, 1.0, yfun)
    @test custom_out.saved == 3
    @test custom_out["t"] == [0.0, 1.0, 2.0]
    @test custom_out["y"] == hcat(yfun.(custom_out["t"])...)

    mktempdir() do dir
        hdf5_out = Output.HDF5Output(joinpath(dir, "always.h5"), Output.always,
                                      "y", "t", Output.nostats, false, nothing, false)
        hdf5_out(y, 0.0, 1.0, yfun)
        hdf5_out(y, 1.0, 1.0, yfun)
        @test hdf5_out.saved == 2
        @test hdf5_out["t"] == [0.0, 1.0]
        @test hdf5_out["y"] == ComplexF64[0 1]
    end
end

@testset "HDF5 vs Memory" begin
    mktempdir() do dir
        fpath = joinpath(dir, "test.h5")
        fpath_comp = joinpath(dir, "test_comp.h5")
        a = 13e-6
        gas = :Ar
        pres = 5
        τ = 30e-15
        λ0 = 800e-9
        grid = Grid.RealGrid(5e-2, 800e-9, (160e-9, 3000e-9), 1e-12)
        m = Capillary.MarcatiliMode(a, gas, pres, loss=false)
        aeff = let m=m
            z -> Modes.Aeff(m, z=z)
        end
        energyfun, energyfunω = Fields.energyfuncs(grid)
        densityfun = let dens0=PhysData.density(gas, pres)
            z -> dens0
        end
        responses = (Nonlinear.Kerr_field(PhysData.γ3_gas(gas)),)
        linop, βfun!, _, _ = LinearOps.make_const_linop(grid, m, λ0)

        inputs = Fields.GaussField(λ0=λ0, τfwhm=τ, energy=1e-6)
        Eω, transform, FT = Amalthea.setup(
            grid, densityfun, responses, inputs, βfun!, aeff)
        statsfun = Stats.collect_stats(grid, Eω,
                                       Stats.ω0(grid),
                                       Stats.energy(grid, energyfunω))
        hdf5 = Output.HDF5Output(fpath, 0, grid.zmax, 51, statsfun)
        hdf5c = Output.HDF5Output(fpath_comp, 0, grid.zmax, 51, statsfun,
                                  compression=true)
        mem = Output.MemoryOutput(0, grid.zmax, 51, statsfun)
        function outfun(args...; kwargs...)
            hdf5(args...; kwargs...)
            hdf5c(args...; kwargs...)
            mem(args...; kwargs...)
        end
        for o in (hdf5, hdf5c, mem)
            o(Dict("λ0" => λ0))
            o("τ", τ)
        end
        Amalthea.run(Eω, grid, linop, transform, FT, outfun, status_period=10)
        @testset "compression=$compressed" for (file_out, compressed) in ((hdf5, false), (hdf5c, true))
            HDF5.h5open(file_out.fpath, "r") do file
                @test read(file["λ0"]) == mem.data["λ0"] == λ0
                @test read(file["τ"]) == mem.data["τ"] == τ
                @test read(file["Eω"]) == mem.data["Eω"]
                @test read(file["stats"]) == mem.data["stats"]
                @test read(file["z"]) == mem.data["z"]
                @test read(file["grid"]) == Grid.to_dict(grid)
                @test read(file["simulation_type"]["field"]) == "field-resolved"
                @test read(file["simulation_type"]["transform"]) == string(transform)
                props = HDF5.get_create_properties(file["Eω"])
                try
                    @test !isempty(props.filters) == compressed
                finally
                    close(props)
                end
            end
        end

        original = read(fpath)
        o = Output.HDF5Output(fpath)
        @test o["Eω"] == mem.data["Eω"]
        @test_throws "Cannot add data to read-only output" o("λ0", 0.0; force=true)
        @test_throws "Cannot add data to read-only output" o(Dict("τ" => 0.0); force=true)
        @test_throws "Cannot add data to read-only output" o(Eω, 0, 0, t -> Eω)
        @test read(fpath) == original
        @test_throws "file not found" Output.HDF5Output(joinpath(dir, "absent.h5"))

        field = mem.data["Eω"]
        @testset "slices in $(typeof(reader))" for reader in (o, mem)
            @test reader["Eω", :, 1] == field[:, 1]
            @test reader["Eω", 1, :] == field[1, :]
            @test reader["Eω", :, 1:5] == field[:, 1:5]
            @test reader["Eω", :, [1, 2, 50]] == field[:, [1, 2, 50]]
            @test reader["Eω", .., 1] == field[:, 1]
            @test reader["Eω", .., [1, 2, 50]] == field[:, [1, 2, 50]]
        end
        ω, sliced, zac = Processing.getEω(o, grid.zmax)
        @test (ω, sliced[:, 1]) == Processing.getEω(grid, field[:, 51])
        @test zac == [grid.zmax]
    end
end

@testset "Continuing" begin
    mktempdir() do dir
        fpath = joinpath(dir, "restart.h5")
        a = 13e-6
        gas = :Ar
        pres = 5
        τ = 30e-15
        λ0 = 800e-9
        grid = Grid.RealGrid(5e-2, 800e-9, (160e-9, 3000e-9), 1e-12)
        m = Capillary.MarcatiliMode(a, gas, pres, loss=false)
        aeff(z) = Modes.Aeff(m, z=z)
        energyfun, energyfunω = Fields.energyfuncs(grid)
        dens0 = PhysData.density(gas, pres)
        densityfun(z) = dens0
        responses = (Nonlinear.Kerr_field(PhysData.γ3_gas(gas)),)
        linop, βfun!, _, _ = LinearOps.make_const_linop(grid, m, λ0)

        # Run with arbitrary error at 3 cm
        inputs = Fields.GaussField(λ0=λ0, τfwhm=τ, energy=1e-6)
        Eω, transform, FT = Amalthea.setup(
            grid, densityfun, responses, inputs, βfun!, aeff)
        statsfun = Stats.collect_stats(grid, Eω,
                                       Stats.ω0(grid),
                                       Stats.energy(grid, energyfunω))
        function interrupt_stats(y, z, dz)
            z > 3e-2 && error("interrupted")
            statsfun(y, z, dz)
        end
        key = "Ar 5 bar, 13 μm, Kerr only, no loss, ω0 and energy"
        output = Output.HDF5Output(fpath, 0, grid.zmax, 51, interrupt_stats; cache_key=key)
        @test_throws "interrupted" Amalthea.run(Eω, grid, linop, transform, FT, output)
        @test 0 < output.saved < 51

        # Run again, starting from 3 cm
        inputs = Fields.GaussField(λ0=λ0, τfwhm=τ, energy=1e-6)
        Eω, transform, FT = Amalthea.setup(
            grid, densityfun, responses, inputs, βfun!, aeff)
        statsfun = Stats.collect_stats(grid, Eω,
                                       Stats.ω0(grid),
                                       Stats.energy(grid, energyfunω))
        original = read(fpath)
        for other in (nothing, "different operator")
            wrong = Output.HDF5Output(fpath, 0, grid.zmax, 51, statsfun; cache_key=other)
            @test_throws ArgumentError Amalthea.run(Eω, grid, linop, transform, FT, wrong)
            @test read(fpath) == original
        end
        output = Output.HDF5Output(fpath, 0, grid.zmax, 51, statsfun; cache_key=key)
        @test_throws ArgumentError Amalthea.run(2Eω, grid, linop, transform, FT, output)
        @test read(fpath) == original
        source = output["meta"]["sourcecode"]
        original_grid = output["grid"]
        Amalthea.run(Eω, grid, linop, transform, FT, output, status_period=5)
        @test output["meta"]["sourcecode"] == source
        @test output["grid"] == original_grid

        # Run from scratch with MemoryOutput
        inputs = Fields.GaussField(λ0=λ0, τfwhm=τ, energy=1e-6)
        Eω, transform, FT = Amalthea.setup(
            grid, densityfun, responses, inputs, βfun!, aeff)
        statsfun = Stats.collect_stats(grid, Eω,
                                       Stats.ω0(grid),
                                       Stats.energy(grid, energyfunω))
        mem = Output.MemoryOutput(0, grid.zmax, 51, statsfun)
        Amalthea.run(Eω, grid, linop, transform, FT, mem, status_period=5)

        @test output.saved == mem.saved == 51
        Eωm = mem["Eω"]
        Eω = output["Eω"]
        Iω = abs2.(Eω)
        Iωm = abs2.(Eωm)
        intensity_error = norm(Iω - Iωm)/norm(Iω)
        @info "Resumed relative spectral intensity error" intensity_error
        @test intensity_error < 1e-7
        @test all(isapprox.(Eωm, Eω, atol=1e-4*maximum(abs.(Eωm))))
        @test all(isapprox.(output["stats"]["ω0"], mem.data["stats"]["ω0"], rtol=1e-6))
        @test all(output["stats"]["energy"] .≈ mem.data["stats"]["energy"])
        @test output["z"] == mem.data["z"]
        @test output["grid"] == Grid.to_dict(grid)
        @test output["simulation_type"]["field"] == "field-resolved"
        @test output["simulation_type"]["transform"] == string(transform)
    end
end

end

@testitem "HDF5 propagation identity" tags=[:io] begin
    using Amalthea
    import HDF5
    import LinearAlgebra: norm

    function simulate(filepath; energy=1e-6, pressure=1.0, flength=0.01, saveN=5,
                      scan=nothing, scanidx=nothing)
        prop_capillary(100e-6, flength, :Ar, pressure; λ0=800e-9,
            τfwhm=30e-15, λlims=(250e-9, 2e-6), trange=200e-15,
            energy, shotnoise=false, plasma=false, raman=false, saveN, filepath, scan, scanidx)
    end
    mktempdir() do dir
        path = joinpath(dir, "original.h5")
        result = simulate(path)
        field = result["Eω"]
        @test simulate(path)["Eω"] == field
        original = read(path)
        for change in ((energy=50e-6,), (pressure=5.0,), (flength=0.02,))
            fresh = simulate(tempname(dir); change...)
            difference = norm(fresh["Eω"] - field) / norm(field)
            @info "Fresh propagation relative field change" change difference
            @test difference > 1e-6
            @test_throws ArgumentError simulate(path; change...)
            @test read(path) == original
        end
        @test_throws ArgumentError simulate(path; saveN=7)
        @test read(path) == original
        HDF5.h5open(path, "r+") do file
            HDF5.delete_object(file["meta/cache"], "identity")
        end
        legacy = read(path)
        @test_throws ArgumentError simulate(path)
        @test read(path) == legacy
        @test Output.HDF5Output(path)["Eω"] == field

        scan = Scan("identity", Scans.LocalExec(); energy=[1e-6, 2e-6])
        point = simulate(dir; scan, scanidx=1)
        before = read(point.fpath)
        changed = Scan("identity", Scans.LocalExec(); energy=[1e-6, 3e-6])
        @test_throws ArgumentError simulate(dir; scan=changed, scanidx=1)
        @test read(point.fpath) == before
    end
end
