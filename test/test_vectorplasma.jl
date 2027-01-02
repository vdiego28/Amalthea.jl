using TestItems

@testitem "Vectorplasma" tags=[:io] begin
    import LinearAlgebra: norm
    using Amalthea

    a, gas, pres = 9e-6, :Ar, 5
    λ0, τfwhm, energy = 1500e-9, 30e-15, 1.7e-6
    grid = Grid.RealGrid(5e-2, λ0, (600e-9, 3000e-9), 1e-12)
    # Repeated windowing depends on the adaptive step sequence after compression.
    # Resolve compression with tighter integrator and quadrature tolerances.
    # Removing plasma must already be visible after 15 mm.
    positions = collect(range(0, grid.zmax; length=11))
    probe = only(findall(==(15e-3), positions))
    density = PhysData.density(gas, pres)
    ionpot = PhysData.ionisation_potential(gas)
    ionrate = Ionisation.IonRateADK(ionpot)

    function spectrum(components, nmodes; plasma=true)
        modes = ntuple(nmodes) do i
            Capillary.MarcatiliMode(a, gas, pres; n=1, m=1, kind=:HE, ϕ=(i-1)*π/2, loss=false)
        end
        pulse() = Fields.GaussField(; λ0, τfwhm, energy=energy/nmodes)
        inputs = nmodes == 1 ? pulse() : ntuple(i -> (mode=i, fields=(pulse(),)), nmodes)
        kerr = Nonlinear.Kerr_field(PhysData.γ3_gas(gas))
        scratch = components == :y ? grid.to : zeros(length(grid.to), 2)
        responses = plasma ? (kerr, Nonlinear.PlasmaCumtrapz(grid.to, scratch, ionrate, ionpot)) : (kerr,)
        field, transform, FT = Amalthea.setup(grid, z -> density, responses, inputs, modes,
                                              components; full=false, rtol=1e-6)
        linop = LinearOps.make_const_linop(grid, modes, λ0)
        stats = Stats.default(grid, field, modes, linop, transform; gas)
        out = Output.MemoryOutput(0, grid.zmax, length(positions), stats)
        Amalthea.run(field, grid, linop, transform, FT, out; rtol=1e-8, status_period=60)
        @test out["z"] == positions
        @test all(isfinite, out["Eω"])
        return dropdims(sum(abs2, out["Eω"]; dims=2); dims=2)
    end

    scalar = spectrum(:y, 1)
    kerr_only = spectrum(:y, 1; plasma=false)
    effect = norm(scalar[:, probe] - kerr_only[:, probe]) / norm(scalar[:, probe])
    @info "Scalar ADK relative spectral effect" effect
    @test effect > 1e-2
    @testset "Linear polarisation at $angle degrees" for (angle, nmodes) in ((0, 1), (45, 2))
        vector = spectrum(:xy, nmodes)
        @test vector[:, 1] ≈ scalar[:, 1] rtol=1e-13
        relative = maximum(norm(vector[:, i] - scalar[:, i]) / norm(scalar[:, i])
                           for i in axes(scalar, 2))
        @info "Maximum scalar/vector spectral error" angle relative
        @test relative < 1e-6
    end
end
