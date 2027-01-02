using TestItems

@testitem "Raman" tags=[:sim_propagation] begin
    import Amalthea: Raman, Maths, Nonlinear, PhysData, Grid
    import QuadGK: quadgk

    args = (1.0, 800e-9, (200e-9, 2000e-9), 40e-12)
    real_grid = Grid.RealGrid(args...)
    env_grid = Grid.EnvGrid(args...)
    @testset "Causality and normalization" begin
        ρ = PhysData.density(:N2, 5.0)
        h = Raman.raman_response(real_grid.to, :N2)
        t = range(-5e-12, stop=20e-12, length=2^16)
        @test h(0.0, ρ) == 0.0
        @test all(iszero, h.(t[t .< 0.0], ρ))
        @test any(!iszero, h.(t[t .> 0.0], ρ))

        period, τ = 1/100e12, 100e-15
        Ω = 2π/period
        hsdo = Raman.RamanRespNormedSingleDampedOscillator(1.0, Ω, τ)
        # A different frequency or damping time can still give unit area.
        # Sample opposite sine extrema about one coherence time apart.
        amplitude = Ω + 1/(Ω*τ^2)
        early, late = period/4, (10 + 3/4)*period
        @test hsdo(-early, ρ) == 0.0
        @test hsdo(early, ρ) ≈ amplitude*exp(-early/τ) rtol=1e-13
        @test hsdo(late, ρ) ≈ -amplitude*exp(-late/τ) rtol=1e-13
        area, err = quadgk(x -> hsdo(x, 1.0), -1e-12, 0.0, 2e-12; rtol=1e-10)
        @test err < 1e-9
        @test area ≈ 1.0 rtol=1e-8
    end

    cases = ((real_grid, :N2, :vibration), (env_grid, :N2, :vibration),
             (env_grid, :H2, :vibration), (env_grid, :H2, :rotation))
    @testset "$gas $branch $(typeof(grid))" for (grid, gas, branch) in cases
        ρ = PhysData.density(gas, 5.0)
        vibration = branch === :vibration
        h = Raman.raman_response(grid.to, gas; vibration, rotation=!vibration)
        response = grid isa Grid.RealGrid ? Nonlinear.RamanPolarField : Nonlinear.RamanPolarEnv
        polarize! = response(grid.to, h)
        pulse = Maths.gauss.(grid.to; fwhm=20e-15)
        field = grid isa Grid.RealGrid ? pulse : complex.(pulse)
        # The nonlinear response accumulates into the caller's buffer.
        P = zero(field)
        polarize!(P, field, ρ)
        @test all(isfinite, P) && any(!iszero, P)

        # The convolution is zero-padded to twice the input length.
        dt = grid.to[2] - grid.to[1]
        gain = -imag.(polarize!.hω)
        @test maximum(gain) > 0
        observed = (argmax(gain)-1) * π / (length(grid.to)*dt)
        expected = vibration ? PhysData.raman_parameters(gas).Ωv : 2π*17.45e12
        @test observed ≈ expected rtol=1e-4
    end
end
