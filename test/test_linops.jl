using TestItems

@testitem "Linops" tags=[:physics] begin
    import Amalthea: PhysData, Grid, LinearOps, Modes, Capillary, Hankel
    import Amalthea.PhysData: wlfreq

    R, Nr, Nx, Ny = 5e-3, 256, 128, 64
    gas, pres, λ0 = :Ar, 1, 800e-9
    nλ = PhysData.ref_index_fun(gas, pres)
    nω(ω; z) = nλ(wlfreq(ω))
    radial = Hankel.QDHT(R, Nr, dim=2)
    cartesian = Grid.FreeGrid(R, Nx, R, Ny)
    function timegrid(model, span)
        args = (1.0, λ0, (400e-9, 2000e-9), span)
        model == :real ? Grid.RealGrid(args...) : Grid.EnvGrid(args...; thg=model == :thg)
    end

    @testset "$model" for model in (:real, :envelope, :thg)
        grid = timegrid(model, 0.2e-12)
        thg = model == :thg
        options = model == :real ? (;) : (; thg)
        @testset "$geometry" for (geometry, space, dims) in
                ((:radial, radial, (Nr,)), (:cartesian, cartesian, (Ny, Nx)))
            # The Cartesian constant operator takes its THG flag positionally.
            fixed = geometry == :cartesian && model != :real ?
                    LinearOps.make_const_linop(grid, space, nλ, thg) :
                    LinearOps.make_const_linop(grid, space, nλ; options...)
            varying! = LinearOps.make_linop(grid, space, nω; options...)
            @test size(fixed) == (length(grid.ω), dims...)
            @test all(isfinite, fixed)
            @test any(x -> real(x) < 0, fixed)
            @test all(x -> real(x) <= 0, fixed)
            # At the carrier the no-THG frame differs by the entire β₀.
            if model != :real
                k = grid.ω0 * nλ(λ0)/PhysData.c
                kperp = geometry == :cartesian ? 0.0 : space.k[1]
                β1 = PhysData.dispersion_func(1, nλ)(λ0)
                expected = β1*grid.ω0 - sqrt(k^2-kperp^2) + (thg ? 0.0 : k)
                @test imag(first(fixed)) ≈ expected
            end
            out = similar(fixed)
            for z in (0.0, 0.5)
                fill!(out, complex(NaN, NaN))
                varying!(out, z)
                @test all(i -> imag(out[i]) ≈ imag(fixed[i]), eachindex(out, fixed))
                @test all(i -> real(out[i]) ≈ real(fixed[i]), eachindex(out, fixed))
            end
        end

        @testset "fast vs delegated pressure gradient" begin
            grid = timegrid(model, 0.5e-12)
            coren, _ = Capillary.gradient(gas, grid.zmax, pres, 0)
            mode = Capillary.MarcatiliMode(125e-6, coren)
            fast!, fastβ! = LinearOps.make_linop(grid, mode, λ0; options...)
            generic!, genericβ! = LinearOps.make_linop(grid, Modes.delegated(mode), λ0; options...)
            @test typeof(fast!) != typeof(generic!)
            @test (fast! isa Capillary.ZDepLinopMarcatili) == (model == :real)
            for (fast, generic, outside) in ((fast!, generic!, 0), (fastβ!, genericβ!, 1))
                actual = zeros(ComplexF64, length(grid.ω))
                reference = similar(actual)
                initial = similar(actual)
                for z in range(0, grid.zmax; length=10)
                    fill!(actual, complex(NaN, NaN))
                    fill!(reference, complex(NaN, NaN))
                    generic(reference, z)
                    if fast isa Capillary.ZDepLinopMarcatili
                        # Compare the same frame first. Delegated modes use a
                        # finite difference, the graded wrapper the chain rule.
                        fast.linop!(actual, z)
                        @test actual == reference
                        old = Modes.dispersion(mode, 1, wlfreq(λ0); z)
                        new = Capillary._gradient_beta1(fast, z)
                        for i in findall(grid.sidx)
                            ω = grid.ω[i]
                            reference[i] += im * (ω * new - ω * old)
                        end
                    end
                    fast(actual, z)
                    @test actual == reference
                    @test all(isfinite, actual)
                    @test all(==(outside), actual[.!grid.sidx])
                    iszero(z) && copyto!(initial, actual)
                end
                @test !isapprox(actual, initial; rtol=1e-6)
            end
        end
    end
end
