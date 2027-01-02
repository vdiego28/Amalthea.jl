# Optional PyPlot integration check. Run once per load order in fresh
# processes, as described in docs/dev/native-port/TESTING.md.
using Amalthea, LinearAlgebra, Test
import FFTW
import Logging
import Printf: @sprintf

order = only(ARGS)
order in ("early", "late") || error("Expected early or late")
Amalthea.set_fftw_mode(:estimate)
@test isfile(NonlinearRHS._LIBAMALTHEA_RHS)
@test Amalthea.backend_report().config.qdht_blas !== :off
A = [2.0 1.0; 1.0 3.0]
expected = [0.6 -0.2; -0.2 0.4]
@test inv(A) ≈ expected
original_blas = string(BLAS.get_config())
order == "early" && @eval import PyPlot
@test_logs min_level=Logging.Warn NonlinearRHS._init_rust_qdht_blas()
import PyPlot
const plt = PyPlot.plt
plt.ioff()

@testset "QDHT and NumPy, PyPlot $order" begin
    np = PyPlot.PyCall.pyimport("numpy")
    @test np.linalg.inv(A) ≈ expected
    @test inv(A) ≈ expected
    @test string(BLAS.get_config()) == original_blas
    fig = plt.figure()
    plt.pcolormesh(1:5, 1:4, reshape(1.:20., 4, 5))
    plt.colorbar()
    @test isnothing(fig.canvas.draw())
    plt.close(fig)
end

function modal_output()
    grid = Grid.RealGrid(0.015, 800e-9, (160e-9, 3000e-9), 300e-15)
    modes = [RectModes.RectMode(50e-6, 10e-6, :Ar, 5, :Ag; n, m) for m in 1:3 for n in 1:6]
    output = Output.MemoryOutput(0., grid.zmax, 3)
    output(Grid.to_dict(grid); group="grid")
    description = "TransModal\n  modes:\n" * join(("    $m" for m in modes), "\n") *
                  "\n  polarisation: x"
    output(Dict("field"=>"field-resolved", "transform"=>description); group="simulation_type")
    spectrum = FFTW.rfft(@. exp(-(grid.t/12e-15)^2) * cos(PhysData.wlfreq(800e-9)*grid.t))
    amplitudes = [i + j*(20-i)/211 for i in 1:18, j in 1:3]
    output.data["Eω"] = reshape(spectrum, :, 1, 1) .* reshape(amplitudes, 1, 18, 3)
    output.data["z"] = [0., 0.005, 0.015]
    output.saved = 3
    return output, amplitudes
end

@testset "Species and mode statistics" begin
    positions = [0., 0.001, 0.004]
    densities = 1e24 .* [1. 2. 3.; 4. 8. 9.]
    stats = Dict("z"=>positions, "density"=>densities,
                 "electrondensity"=>densities .* [0.1, 0.2], "energy"=>ones(3))
    for modal in (false, true)
        output = if modal
            simulation, _ = modal_output()
            stats["energy"] = ones(18, 3)
            simulation.data["stats"] = stats
            simulation
        else
            Dict("simulation_type"=>Dict("transform"=>"TransModeAvg"), "stats"=>stats)
        end
        saved = deepcopy(stats)
        pulse, gas = Plotting.stats(output; species=(:Ar, :Kr))
        @test isnothing(pulse.canvas.draw())
        @test isnothing(gas.canvas.draw())
        axis = only(pulse.get_axes())
        @test length(axis.get_lines()) == (modal ? 18 : 1)
        if modal
            legend = axis.get_legend()
            @test length(legend.get_texts()) == 18
            bounds = legend.get_window_extent()
            @test 0 <= bounds.x0 < bounds.x1 <= pulse.bbox.width
            @test 0 <= bounds.y0 < bounds.y1 <= pulse.bbox.height
        end
        @test length(gas.get_axes()) == 3
        for (ax, data) in zip(gas.get_axes(), (stats["electrondensity"]*1e-6,
                                                repeat([10., 20.], 1, 3), densities*1e-6))
            @test [t.get_text() for t in ax.get_legend().get_texts()] == ["Ar", "Kr"]
            @test length(ax.get_lines()) == 2
            for (i, line) in enumerate(ax.get_lines())
                @test line.get_xdata() ≈ 100positions
                @test line.get_ydata() ≈ data[i, :]
            end
        end
        @test stats == saved
        plt.close("all")
    end
end

@testset "Modal slice selection and styles" begin
    output, amplitudes = modal_output()
    ids = [string(n, m) for m in 1:3 for n in 1:6]
    @test Plotting.get_modes(output) == (true, ids)
    zs = output["z"][[2, 3]]
    for plot in (Plotting.time_1D, Plotting.spec_1D)
        @test_throws ArgumentError plot(output, zs; modes=Int[])
        reference = plot(output, zs; modes=1)
        firstmode = [line.get_ydata() for line in only(reference.get_axes()).get_lines()]
        @test length(firstmode) == 2
        @test all(y -> maximum(y) > 0, firstmode)
        plt.close(reference)
        for selected in (1:5, 1:6, nothing, 2:6:18, 6:6, 6, :sum)
            fig = plot(output, zs; modes=selected)
            @test isnothing(fig.canvas.draw())
            lines = only(fig.get_axes()).get_lines()
            indices = selected === :sum ? [0] : isnothing(selected) ? (1:18) :
                      selected isa Integer ? [selected] : selected
            n = length(indices)
            @test length(lines) == 2n
            for (s, z) in enumerate(zs)
                row = lines[(s-1)*n+1:s*n]
                @test length(unique(line.get_color() for line in row)) == n
                for (line, i) in zip(row, indices)
                    label = i == 0 ? join(ids, "+") : ids[i]
                    @test line.get_label() == @sprintf("%.2f cm (%s)", 100z, label)
                    power = abs2.(amplitudes[:, s+1])
                    expected = (i == 0 ? sum(power) : power[i]) / power[1]
                    @test line.get_ydata() ≈ expected .* firstmode[s]
                end
                if n > 1
                    @test lines[1].get_linestyle() != lines[n+1].get_linestyle()
                    @test lines[1].get_color() == lines[n+1].get_color()
                end
            end
            plt.close(fig)
        end
    end
end
