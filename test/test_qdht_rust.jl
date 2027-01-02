using TestItems

@testitem "Rust QDHT equivalence" tags=[:rust] begin
    using Amalthea
    import Hankel
    import LinearAlgebra: mul!, ldiv!, norm
    import Random: MersenneTwister
    include("backend_controls.jl")

    function check_matrix(T, h, q, n_time)
        rng = MersenneTwister(471)
        input = randn(rng, T, n_time, q.N)
        for (julia!, rust!, scale) in ((mul!, NonlinearRHS._qdht_mul!, q.scaleRK),
                                      (ldiv!, NonlinearRHS._qdht_ldiv!, inv(q.scaleRK)))
            ref = similar(input)
            julia!(ref, q, input)
            actual = copy(input)
            @test rust!(actual, h, q) === actual
            @test actual ≈ ref rtol=1e-13
            @test actual ≈ (input * transpose(q.T)) .* scale rtol=1e-13
            wrong_shape = copy(input[:, 1:end-1])
            @test_throws "returned -1" rust!(wrong_shape, h, q)
            @test wrong_shape == input[:, 1:end-1]
        end
        roundtrip = copy(input)
        NonlinearRHS._qdht_mul!(roundtrip, h, q)
        NonlinearRHS._qdht_ldiv!(roundtrip, h, q)
        @test roundtrip ≈ input rtol=1e-8  # finite QDHT matrix is approximately involutory
    end

    function radial_run(q, toggle; nonlinear=true)
        # Isolate the older Julia/Rust transform. A resident solver would
        # bypass both TransRadial methods, rendering the comparison empty.
        observed_solve(RK45.PreconStepper; native="0", legacy="0") do
            withenv("AMALTHEA_USE_RUST_QDHT" => toggle) do
                gas, pressure, λ0 = :Ar, 1.2, 800e-9
                grid = Grid.RealGrid(0.3, λ0, (400e-9, 2000e-9), 0.2e-12)
                density = PhysData.density(gas, pressure)
                index = PhysData.ref_index_fun(gas, pressure)
                rate = Ionisation.IonRatePPTCached(gas, λ0)
                @test isnothing(rate.rust_handle)
                plasma = Nonlinear.PlasmaCumtrapz(grid.to, grid.to, rate,
                                                  PhysData.ionisation_potential(gas))
                responses = nonlinear ? (Nonlinear.Kerr_field(PhysData.γ3_gas(gas)), plasma) :
                                        (Nonlinear.Kerr_field(0.0),)
                linop = LinearOps.make_const_linop(grid, q, index)
                normalise = NonlinearRHS.const_norm_radial(grid, q, index)
                beam = Fields.GaussGaussField(; λ0, τfwhm=20e-15, energy=2e-6,
                                                w0=150e-6, propz=-0.15)
                input, transform, ft = Amalthea.setup(grid, q, z -> density, normalise, responses, beam)
                handle = transform.rust_ht
                @test isnothing(handle) == (toggle == "0")
                if toggle == "1"
                    @test handle isa NonlinearRHS.RustQdhtHandle
                    @test handle.ptr != C_NULL
                end
                out = Output.MemoryOutput(0, grid.zmax, 3)
                try
                    Amalthea.run(input, grid, linop, transform, ft, out;
                                init_dz=0.005, min_dz=0.005, max_dz=0.005)
                    @test out["z"] == [0, 0.15, 0.3]
                    return out["Eω"]
                finally
                    isnothing(handle) || finalize(handle)
                end
            end
        end
    end

    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        @testset "QDHT mul!, ldiv! and inverse, BLAS $policy" for policy in ("off", "auto", "on")
            q = Hankel.QDHT(4e-3, 64, dim=2)
            h = withenv("AMALTHEA_USE_RUST_QDHT" => "1", "AMALTHEA_QDHT_BLAS" => policy,
                        "AMALTHEA_NATIVE_DETERMINISTIC" => "0") do
                NonlinearRHS._make_rust_qdht_handle(q, 256)
            end
            @test h isa NonlinearRHS.RustQdhtHandle
            try
                @testset "$T" for T in (Float64, ComplexF64)
                    check_matrix(T, h, q, 256)
                end
            finally
                finalize(h)
                @test h.ptr == C_NULL
            end
        end
        @testset "Full radial simulation equivalence" begin
            q = Hankel.QDHT(2e-3, 64, dim=2)
            oracle = radial_run(q, "0")
            native = radial_run(q, "1")
            linear = radial_run(q, "0"; nonlinear=false)
            @test native[:, :, 1] == oracle[:, :, 1] == linear[:, :, 1]
            for k in 2:3
                delta = norm(native[:, :, k] - oracle[:, :, k]) / norm(oracle[:, :, k])
                effect = norm(linear[:, :, k] - oracle[:, :, k]) / norm(oracle[:, :, k])
                println("Per-kernel QDHT plane $k rel=$delta, nonlinear effect=$effect")
                @test delta < 1e-10
                @test effect > 1e-6
            end
        end
        @testset "Default and explicit opt-out" begin
            q = Hankel.QDHT(2e-3, 32, dim=2)
            for value in (nothing, "0")
                withenv("AMALTHEA_USE_RUST_QDHT" => value) do
                    @test isnothing(NonlinearRHS._make_rust_qdht_handle(q, 256))
                end
            end
        end
    end
end
