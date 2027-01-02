using TestItems

@testitem "Tapers" tags=[:physics] begin
    using Amalthea
    import LinearAlgebra: norm

    a, gas, pres, λ0 = 13e-6, :Ar, 5, 800e-9
    density = PhysData.density(gas, pres)
    densityfun(z) = density
    grid_for(L) = Grid.RealGrid(L, λ0, (160e-9, 3000e-9), 0.5e-12)
    function propagate(grid, radius, energy; modal=false)
        mode = Capillary.MarcatiliMode(radius, gas, pres; loss=false, model=:full)
        responses = (Nonlinear.Kerr_field(PhysData.γ3_gas(gas)),)
        pulse = Fields.GaussField(; λ0, τfwhm=30e-15, energy)
        if modal
            linop = LinearOps.make_linop(grid, (mode,), λ0)
            setup = Amalthea.setup(grid, densityfun, responses, pulse, (mode,), :y; full=false)
        else
            make = radius isa Number ? LinearOps.make_const_linop : LinearOps.make_linop
            linop, βfun! = make(grid, mode, λ0)
            setup = Amalthea.setup(grid, densityfun, responses, pulse, βfun!, z -> Modes.Aeff(mode; z))
        end
        stats = Stats.collect_stats(grid, setup[1], Stats.ω0(grid))
        output = Output.MemoryOutput(0, grid.zmax, 201, stats)
        RK45._LAST_STEPPER_TYPE[] = nothing
        withenv("AMALTHEA_USE_RUST_NATIVE" => "1", "AMALTHEA_USE_RUST_STEPPER" => "0",
                "AMALTHEA_NATIVE_GPU" => "off") do
            Amalthea.run(setup[1], grid, linop, setup[2], setup[3], output; status_period=30)
        end
        native = (modal || radius isa Number) && isfile(RK45._LIBAMALTHEA_RK45)
        @test RK45._LAST_STEPPER_TYPE[] <: (native ? RK45.RustNativeStepper : RK45.PreconStepper)
        @test output["z"] == collect(range(0, grid.zmax; length=201))
        Iω = reshape(abs2.(output["Eω"]), length(grid.ω), 201)
        @test all(isfinite, Iω)
        @test norm(Iω[:, end] - Iω[:, 1]) > 0.01norm(Iω[:, 1])
        return Iω
    end

    @testset "mode-average vs modal" begin
        grid = grid_for(0.1)
        taper(z) = a*(1-z/(4grid.zmax))
        avg = propagate(grid, taper, 600e-9)
        modal = propagate(grid, taper, 600e-9; modal=true)
        constant = propagate(grid, a, 600e-9)
        relative = norm(avg - modal)/sqrt(norm(avg)*norm(modal))
        effect = norm(avg - constant)/norm(constant)
        @info "Relative taper difference and effect" relative effect
        @test relative < 0.004
        @test effect > 0.04
    end

    @testset "constant vs function" begin
        grid = grid_for(0.05)
        constant = propagate(grid, a, 1e-6)
        fixed = propagate(grid, z -> a, 1e-6)
        relative = norm(fixed - constant)/norm(constant)
        @info "Relative fixed radius error" relative
        @test relative < 1e-6
    end
end
