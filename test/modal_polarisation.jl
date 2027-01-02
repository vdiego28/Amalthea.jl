# Shared by the real-field and envelope tests. Build new operators, responses
# and statistics for every orientation so scratch never crosses simulations.
using Amalthea
import LinearAlgebra: norm

function polarised_run(grid, modes, components, pressure, τfwhm, energy;
                       stats_components=components)
    density = PhysData.density(:Ar, pressure)
    kerr = grid isa Grid.EnvGrid ? Nonlinear.Kerr_env : Nonlinear.Kerr_field
    responses = (kerr(PhysData.γ3_gas(:Ar)),)
    pulse() = Fields.GaussField(; λ0=800e-9, τfwhm, energy=energy/length(modes))
    inputs = length(modes) == 1 ? pulse() :
        ntuple(i -> (mode=i, fields=(pulse(),)), length(modes))
    field, transform, FT = Amalthea.setup(grid, z -> density, responses, inputs,
                                          modes, components; full=true)
    _, energyfunω = Fields.energyfuncs(grid)
    stats = Stats.collect_stats(grid, field, Stats.ω0(grid),
                                Stats.peakintensity(grid, modes; components=stats_components),
                                Stats.fwhm_r(grid, modes; components=stats_components),
                                Stats.energy(grid, energyfunω))
    output = Output.MemoryOutput(0, grid.zmax, 201, stats)
    linop = LinearOps.make_const_linop(grid, modes, 800e-9)
    init_dz = grid isa Grid.EnvGrid ? 1e-3 : 1e-4
    Amalthea.run(field, grid, linop, transform, FT, output; status_period=30, init_dz)
    @test output["z"] == collect(range(0, grid.zmax; length=201))
    @test all(isapprox.(output["stats"]["energy"][:, 1], energy/length(modes); rtol=1e-6))
    return output
end

function compare_rotations(first, rotated)
    spectrum(out) = dropdims(sum(abs2, out["Eω"]; dims=2); dims=2)
    reference = spectrum(first)
    @test norm(reference[:, end] - reference[:, 1]) > 1e-3 * norm(reference[:, 1])
    rel = norm(reference - spectrum(rotated)) / norm(reference)
    @info "Rotated relative spectral error" rel
    @test rel < 1.07e-12
    stats, other = first["stats"], rotated["stats"]
    for name in ("peakintensity", "fwhm_r")
        @test size(stats[name]) == size(other[name])
        @test all(stats[name] .≈ other[name])
    end
    @test all(sum(stats["energy"]; dims=1) .≈ sum(other["energy"]; dims=1))
end

function check_linear_polarisation(grid)
    pressure, τfwhm, energy = 5, 30e-15, 1e-6
    mode(ϕ) = Capillary.MarcatiliMode(13e-6, :Ar, pressure; n=1, m=1, kind=:HE, ϕ, loss=false)
    stats_components = grid isa Grid.EnvGrid ? :xy : :y
    single = polarised_run(grid, (mode(0.0),), :y, pressure, τfwhm, energy; stats_components)
    rotated = polarised_run(grid, (mode(0.0), mode(π/2)), :xy, pressure, τfwhm, energy)
    compare_rotations(single, rotated)
end
