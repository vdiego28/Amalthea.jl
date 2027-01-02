using TestItems

@testitem "Grid" tags=[:physics] begin
    import Amalthea: Grid, PhysData
    import FFTW

    args = (1.0, 800e-9, (160e-9, 3000e-9), 10e-12)
    @testset "$kind" for kind in (:real, :envelope, :thg)
        real_grid = kind == :real
        constructor = real_grid ? Grid.RealGrid : Grid.EnvGrid
        grid = real_grid ? constructor(args...) : constructor(args...; thg=kind == :thg)
        @test grid.zmax == args[1]
        @test grid.referenceλ == args[2]
        @test (length(grid.to) > length(grid.t)) == (kind != :envelope)
        @test any(grid.sidx) && !all(grid.sidx)
        @test all(iszero, grid.ωwin[.!grid.sidx])
        if !real_grid
            @test grid.ω0 ≈ 2π*PhysData.c/args[2]
        end
        for (t, ω, window) in ((grid.t, grid.ω, grid.twin), (grid.to, grid.ωo, grid.towin))
            n = length(t)
            dt = t[2] - t[1]
            @test ispow2(n) && n*dt >= args[4]
            @test t[n÷2+1] == 0
            @test length(ω) == (real_grid ? n÷2+1 : n)
            expected = real_grid ? 2π*FFTW.rfftfreq(n, 1/dt) :
                                   2π*FFTW.fftfreq(n, 1/dt) .+ grid.ω0
            @test ω ≈ expected rtol=1e-10
            @test length(window) == n && all(0 .<= window .<= 1)
            @test window[n÷2+1] == 1 && first(window) == last(window) == 0
        end
        Grid.validate(grid)
        d = Grid.to_dict(grid)
        @test Set(keys(d)) == Set(string.(fieldnames(typeof(grid))))
        copy_grid = Grid.from_dict(constructor, deepcopy(d))
        @test typeof(grid) == typeof(copy_grid)
        for field in fieldnames(typeof(grid))
            @test getproperty(copy_grid, field) == getproperty(grid, field)
        end
        for field in ("towin", "ωwin", "sidx")
            malformed = merge(d, Dict(field => d[field][1:end-1]))
            @test_throws AssertionError Grid.from_dict(constructor, malformed)
        end
    end

    @testset "FreeGrid" begin
        Rx, Nx, Ry, Ny = 1e-3, 64, 2e-3, 32
        grid = Grid.FreeGrid(Rx, Nx, Ry, Ny)
        for (x, k, R, n) in ((grid.x, grid.kx, Rx, Nx), (grid.y, grid.ky, Ry, Ny))
            @test length(x) == length(k) == n
            @test x[n÷2+1] == 0
            @test all(diff(x) .≈ (2.2R/n))
            @test k ≈ 2π*FFTW.fftfreq(n, n/(2.2R))
        end
        @test size(grid.r) == size(grid.xywin) == (1, Ny, Nx)
        @test grid.r[1, :, :] ≈ hypot.(grid.x', grid.y)
        @test grid.xywin[1, Ny÷2+1, Nx÷2+1] == 1
        @test all(iszero, grid.xywin[1, :, 1]) && all(iszero, grid.xywin[1, 1, :])

        symmetric = Grid.FreeGrid(Rx, Nx)
        @test symmetric.x == symmetric.y == grid.x
        @test symmetric.kx == symmetric.ky == grid.kx
        @test symmetric.r[1, :, :] == transpose(symmetric.r[1, :, :])
    end
end
