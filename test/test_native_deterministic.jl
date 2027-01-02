using TestItems

@testitem "Native deterministic mode (AMALTHEA_NATIVE_DETERMINISTIC)" tags=[:rust] begin
    using Amalthea
    include("native_spatial.jl")

    # The process-global BLAS provider may already be initialized by
    # another item. The policy must still apply independently per handle.
    function radial_fields(case, policy, deterministic)
        (; rhs, linop, input, grid, dt) = case
        s = withenv("AMALTHEA_QDHT_BLAS" => policy,
                    "AMALTHEA_NATIVE_DETERMINISTIC" => deterministic) do
            @test Config.backend_config().deterministic == (deterministic == "1")
            RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, dt; min_dt=dt, max_dt=dt)
        end
        try
            @test RK45._native_backend(s) === :cpu
            endpoint = field_at!(s, grid.zmax)
            @test relative_error(endpoint, input .* exp.(linop .* grid.zmax)) > 1e-6
            return (; endpoint, accepted=copy(s.yn))
        finally
            finalize(s._handle)
        end
    end

    if !isfile(RK45._LIBAMALTHEA_RK45)
        @test_skip isfile(RK45._LIBAMALTHEA_RK45)
    else
        with_backend_defaults() do
            case = spatial_kerr(Grid.RealGrid, true; distance=0.01)
            before = radial_fields(case, nothing, "1")
            @testset "Deterministic before legacy construction" begin
                @test isequal(before, radial_fields(case, nothing, "1"))
            end
            h = withenv("AMALTHEA_USE_RUST_QDHT" => "1", "AMALTHEA_QDHT_BLAS" => "1") do
                NonlinearRHS._make_rust_qdht_handle(case.space, length(case.grid.to))
            end
            @test h isa NonlinearRHS.RustQdhtHandle
            try
                off = radial_fields(case, "off", nothing)
                on = radial_fields(case, "on", nothing)
                @testset "Above the automatic BLAS threshold" begin
                    @test isequal(radial_fields(case, "auto", nothing), on)
                    @test isequal(off, radial_fields(case, "on", "1"))
                    # Distinct accumulation orders make activation observable
                    # on this nontrivial input. Keep the numerical bound too.
                    @test on.accepted != off.accepted
                    @test on.accepted ≈ off.accepted rtol=1e-12
                    @test on.endpoint ≈ off.endpoint rtol=1e-12
                end
                @testset "Deterministic after legacy construction and reset" begin
                    @test isequal(before, off)
                    @test isequal(before, radial_fields(case, nothing, "1"))
                    @test isequal(on, radial_fields(case, nothing, nothing))
                end
            finally
                finalize(h)
            end
        end
    end
end
