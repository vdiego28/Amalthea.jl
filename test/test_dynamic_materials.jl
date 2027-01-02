using TestItems

@testitem "Dynamic material registry" tags=[:physics] begin
    using Amalthea
    registry = PhysData._user_materials
    before = copy(registry)
    try
        density = PhysData.dens_1bar_0degC[:HeB]
        PhysData.register_material!(:TestGas;
            B=[4977.77e-8, 1856.94e-8], C=[28.54e-6, 7.76e-3],
            chi3=3.43e-28, ionisation_potential=24.587,
            quantum_numbers=(1, 0, 1), reference_density=density)
        # Registered gases use ideal gas density. Compare susceptibilities
        # per particle to remove the real-gas correction from the HeB oracle.
        @test PhysData.ref_index(:TestGas, 800e-9) ≈ PhysData.ref_index(:HeB, 800e-9) rtol=1e-6
        for λ in (400e-9, 800e-9, 1030e-9)
            χ(g) = (PhysData.ref_index(g, λ)^2 - 1) / PhysData.density(g)
            @test χ(:TestGas) ≈ χ(:HeB) rtol=1e-10
        end
        @test PhysData.ref_index(:TestGas, 800e-9, 0) == 1
        @test PhysData.γ3_gas(:TestGas)*density ≈ 3.43e-28
        @test PhysData.ionisation_potential(:TestGas; unit=:eV) == 24.587
        @test PhysData.quantum_numbers(:TestGas) == (1, 0, 1)
        @test PhysData.pressure(:TestGas, PhysData.density(:TestGas, 2., 400.), 400.) ≈ 2.

        PhysData.register_material!(:TestGlass;
            B=[0.6961663, 0.4079426, 0.8974794],
            C=[0.0684043^2, 0.1162414^2, 9.896161^2],
            type=:glass, n2=2.7e-20)
        @test PhysData.ref_index(:TestGlass, 800e-9) ≈ PhysData.ref_index(:SiO2, 800e-9; lookup=false) rtol=1e-6
        @test PhysData.n2(:TestGlass) == 2.7e-20
        @test_throws "Ionisation potential not set" PhysData.ionisation_potential(:TestGlass)
        @test_throws "Quantum numbers not set" PhysData.quantum_numbers(:TestGlass)

        mktempdir() do dir
            path = joinpath(dir, "materials.toml")
            write(path, """
            [FileGlass]
            B = [1.25]
            C = [0]
            type = "glass"
            n2 = 1.4e-20
            [FileGas]
            B = [0.0001]
            C = [0.0]
            ionisation_potential_eV = 12.5
            quantum_numbers = [2, 1, 1]
            reference_density = 2.5e25
            chi3 = 3.0e-28
            """)
            PhysData.register_material!(path)
            PhysData.register_material!(:TupleGlass, (; B=[1.25], C=[0.0], type=:glass, n2=1.4e-20))
            for glass in (:FileGlass, :TupleGlass)
                @test PhysData.ref_index(glass, 800e-9) ≈ 1.5
                @test PhysData.n2(glass) == 1.4e-20
            end
            @test PhysData.ionisation_potential(:FileGas; unit=:eV) == 12.5
            @test PhysData.ionisation_potential(:FileGas) ≈ 12.5 * PhysData.electron
            @test PhysData.quantum_numbers(:FileGas) === (2, 1, 1)
            @test PhysData.γ3_gas(:FileGas) * 2.5e25 ≈ 3e-28
            @test PhysData.ref_index(:FileGas, 800e-9, 0) == 1
        end

        mktempdir() do dir
            out = prop_capillary(100e-6, 0.1, :TestGas, 1;
                λ0=800e-9, τfwhm=10e-15, energy=1e-12, trange=400e-15,
                λlims=(200e-9, 4e-6), shotnoise=false, PPT_options=Dict(:cachedir => dir))
            @test out["z"] == collect(range(0, 0.1; length=201))
            @test all(isfinite, out["Eω"])
            @test Processing.energy(out)[1] ≈ 1e-12 rtol=1e-6
            @test !isapprox(out["Eω"][:, end], out["Eω"][:, 1]; rtol=1e-4)
        end
    finally
        for name in (:TestGas, :TestGlass, :FileGas, :FileGlass, :TupleGlass)
            haskey(before, name) ? (registry[name] = before[name]) : delete!(registry, name)
        end
    end
    @test isequal(registry, before)
end
