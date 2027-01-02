using TestItems

@testitem "Noise" tags=[:fields] begin
using Amalthea
import Amalthea: Interface, NonlinearRHS, Fields, Grid
import Test: @test, @testset, @test_throws
import Random: MersenneTwister
import Logging: with_logger, NullLogger

args = (100e-6, 0.01, :He, 1)
kwargs = (; λ0=800e-9, τfwhm=10e-15, energy=1e-12,
           trange=400e-15, λlims=(200e-9, 4e-6), plasma=false, raman=false)

@testset "generate_noise_field $GridType" for GridType in (Grid.RealGrid, Grid.EnvGrid)
    grid = GridType(0.1, 800e-9, (200e-9, 4e-6), 400e-15)
    noise(seed, n=1) = Fields.generate_noise_field(grid; rng=MersenneTwister(seed), nmodes=n)
    default = Fields.generate_noise_field(grid)
    @test size(default) == size(grid.ω)
    @test eltype(default) == ComplexF64
    @test all(isfinite, default) && any(!iszero, default)
    @test noise(42) != noise(123)
    @test noise(42) == noise(42)
    @test noise(42) == Fields.ShotNoise(MersenneTwister(42))(grid)

    # Parseval's energy per DFT bin is |Eω|² Δt / N. Real fields use
    # half the analytic-signal amplitude, hence a factor of four in energy.
    factor = GridType === Grid.RealGrid ? 4 : 1
    expected = PhysData.ħ .* grid.ω
    if GridType === Grid.EnvGrid
        expected[.!grid.sidx] .= 0
        @test any(.!grid.sidx) && all(iszero, default[.!grid.sidx])
    end
    dt = grid.t[2] - grid.t[1]
    for n in (1, 3)
        nf = noise(99, n)
        @test size(nf) == (n == 1 ? size(grid.ω) : (length(grid.ω), n))
        @test eltype(nf) == ComplexF64
        @test nf == noise(99, n)
        for j in 1:n
            observed = factor .* abs2.(nf[:, j]) .* dt ./ length(grid.t)
            @test all(isapprox.(observed, expected; rtol=1e-12))
            @test any(!iszero, nf[:, j])
            for k in 1:j-1
                @test nf[:, j] != nf[:, k]
                @test abs.(nf[:, j]) ≈ abs.(nf[:, k]) rtol=1e-13
            end
        end
    end
end

@testset "Seeded input noise, envelope=$envelope modes=$modes" for envelope in (false, true), modes in (:HE11, 2)
    setup(noise, seed) = with_logger(NullLogger()) do
        Interface.prop_capillary_args(args...; kwargs..., envelope, modes,
            shotnoise=noise, rng=MersenneTwister(seed))
    end
    default = with_logger(NullLogger()) do
        Interface.prop_capillary_args(args...; kwargs..., envelope, modes, rng=MersenneTwister(42))
    end
    noisy = setup(true, 42)
    @test default[1] == noisy[1]
    explicit = setup(:input, 42)
    another = setup(true, 43)
    clean = setup(false, 42)
    clean2 = setup(false, 43)
    @test noisy[1] == explicit[1]
    @test noisy[1] != another[1]
    @test noisy[1] != clean[1]
    @test clean[1] == clean2[1]
    noise_buffer = modes == 2 ? :Emω_noise : :Et_noise
    @test isnothing(getproperty(noisy[4], noise_buffer))
    @test isnothing(getproperty(clean[4], noise_buffer))
    if modes == 2
        delta = noisy[1] - clean[1]
        @test any(!iszero, delta[:, 1])
        @test any(!iszero, delta[:, 2])
        @test delta[:, 1] != delta[:, 2]
    end
    # Guard the low-level path too: a nonlinear-only source must not be usable.
    grid, t = noisy[2], noisy[4]
    if modes == 2
        @test t isa NonlinearRHS.TransModal
        @test_throws "Nonlinear noise_field was withdrawn" NonlinearRHS.TransModal(
            grid, t.ts, t.FT, t.resp, t.densityfun, t.norm!; noise_field=zero(noisy[1]))
    else
        @test t isa NonlinearRHS.TransModeAvg
        @test_throws "Nonlinear noise_field was withdrawn" NonlinearRHS.TransModeAvg(
            grid, t.FT, t.resp, t.densityfun, t.norm!, t.aeff; noise_field=zero(noisy[1]))
    end
end

@testset "Withdrawn and invalid noise models" begin
    for noise in (:modified, :invalid)
        @test_throws DomainError Interface.prop_capillary_args(args...;
            kwargs..., shotnoise=noise)
    end
end

@testset "GNLSE defaults use seeded input noise" begin
    setup(seed; kwargs...) = with_logger(NullLogger()) do
        Interface.prop_gnlse_args(1e-3, 0.01, [0.0, 0.0, -20e-27];
            λ0=800e-9, τfwhm=10e-15, energy=1e-12,
            trange=400e-15, λlims=(200e-9, 4e-6), raman=false,
            rng=MersenneTwister(seed), kwargs...)
    end
    noisy = setup(42)
    @test noisy[1] == setup(42; shotnoise=true)[1]
    @test noisy[1] == setup(42; shotnoise=:input)[1]
    @test noisy[1] != setup(42; shotnoise=false)[1]
    @test noisy[1] != setup(43)[1]
    @test isnothing(noisy[4].Et_noise)
end
end
