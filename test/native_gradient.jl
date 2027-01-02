include("native_comparison.jl")

function gradient_case(gas, distance, pressure; kwargs...)
    input, grid, linop, rhs, _, _ = with_logger(NullLogger()) do
        Interface.prop_capillary_args(125e-6, distance, gas, pressure; λ0=800e-9,
            shotnoise=false, plasma=false, raman=false, kwargs...)
    end
    @test rhs isa NonlinearRHS.TransModeAvg
    if pressure isa Tuple
        @test linop isa Capillary.ZDepLinopMarcatili
        @test linop.densf === rhs.densityfun
    end
    return (; input, grid, linop, rhs)
end

function check_reduced_attenuation()
    with_backend_defaults() do
        distance, dt = 0.02, 0.002
        case = gradient_case(:He, distance, (0.5, 1.5); model=:reduced, kerr=false,
            λlims=(400e-9, 2000e-9), trange=300e-15, τfwhm=20e-15, energy=1e-6)
        (; grid, input, linop, rhs) = case
        # With the reduced model the waveguide loss is independent of gas
        # density. The constant operator obtains it from scalar Modes.α.
        mode = Capillary.MarcatiliMode(125e-6, :He, 1.0; model=:reduced)
        fixed = first(LinearOps.make_const_linop(grid, mode, grid.referenceλ))
        @test all(<(0), real.(fixed[grid.sidx]))
        opts = (; min_dt=dt, max_dt=dt)
        jl = RK45.PreconStepper(rhs, linop, copy(input), 0.0, dt; opts...)
        ru = RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, dt; flength=distance, opts...)
        try
            op = similar(input)
            for z in (0.0, 0.37distance, distance)
                linop(op, z)
                @test real.(op) ≈ real.(fixed) rtol=1e-13
                @test real.(native_operator(ru, z)) ≈ real.(fixed) rtol=1e-13
            end
            fields = check_solve!(jl, ru, distance)
            attenuated = abs.(input) .* exp.(real.(fixed) .* distance)
            @test relative_error(attenuated, abs.(input)) > 1e-4
            for field in (fields.oracle, fields.native)
                @test relative_error(abs.(field), attenuated) < 1e-13
            end
        finally
            finalize(ru._handle)
        end
    end
end

function check_complex_gradient()
    with_backend_defaults() do
        distance = 0.0002
        @testset "$gas $model" for gas in (:N2O, :CH4, :SF6), model in (:full, :reduced)
            options = (; λlims=(200e-9, 1700e-9), trange=300e-15,
                       τfwhm=20e-15, energy=500e-6, model)
            case = gradient_case(gas, distance, (2.0, 4.0); options...)
            (; linop, grid, input) = case
            core, _ = Capillary.gradient(gas, distance, 2.0, 4.0)
            coefficient = core.γ(grid.referenceλ * 1e6)
            @test coefficient isa Complex && iszero(imag(coefficient))
            @test linop.γ0 ≈ real(coefficient) rtol=1e-13
            @test linop.model == model
            # Hide the metadata to force the generic Julia implementation.
            mode = Capillary.MarcatiliMode(125e-6, (ω; z) -> core(ω; z); model)
            generic, _ = LinearOps.make_linop(grid, mode, grid.referenceλ)
            @test !(generic isa Capillary.ZDepLinopMarcatili)
            @testset "Operator at $z" for z in (0.0, 0.000037, 0.000137, distance, 0.00024)
                expected = fill!(similar(input), NaN)
                actual = fill!(similar(input), NaN)
                generic(expected, z)
                # Compare at the same frame velocity. First retain the
                # generic finite-difference control, then verify the new
                # velocity against an independent scalar β derivative.
                linop.linop!(actual, z)
                @test relative_error(actual, expected) < 1e-13
                ω0 = PhysData.wlfreq(grid.referenceλ)
                reference = setprecision(BigFloat, 1024) do
                    β(ω) = ω / PhysData.c * real(Capillary.neff(mode, ω; z))
                    Float64(Maths.derivative(β, BigFloat(ω0), 1))
                end
                frame = Capillary._gradient_beta1(linop, z)
                @test frame ≈ reference rtol=1e-14
                old = Modes.dispersion(mode, 1, ω0; z)
                for i in findall(grid.sidx)
                    expected[i] += im * (grid.ω[i] * frame - grid.ω[i] * old)
                end
                linop(actual, z)
                @test relative_error(actual, expected) < 1e-13
            end
            @test case.rhs.densityfun(0.00024) == case.rhs.densityfun(distance)
            profile_step(case, 1e-7, 1e-13; fixed=true)
            control = gradient_case(gas, distance, 2.0; options...)
            compare_profile(case, control, 1e-5; effect_floor=1e-5)
        end
    end
end

function check_beta1(case, core, positions)
    (; rhs, linop, grid, input) = case
    mode = Capillary.MarcatiliMode(125e-6, core)
    ω0 = PhysData.wlfreq(grid.referenceλ)
    ru = RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, 0.01; flength=grid.zmax)
    try
        @test RK45._native_backend(ru) === :cpu
        @testset "Density and β₁ at $z" for z in positions
            density, beta1 = Ref(NaN), Ref(NaN)
            rc = GC.@preserve ru ccall((:native_debug_beta1_at, RK45._LIBAMALTHEA_RK45),
                Cint, (Ptr{Cvoid}, Float64, Ref{Float64}, Ref{Float64}),
                ru._handle.ptr, z, density, beta1)
            @test rc == 0
            @test density[] ≈ core.densf(z) rtol=1e-13
            expected = setprecision(BigFloat, 1024) do
                β(ω) = ω / PhysData.c * real(Capillary.neff(mode, ω; z))
                Float64(Maths.derivative(β, BigFloat(ω0), 1))
            end
            err = abs(beta1[] / expected - 1)
            @test err < 1e-14
            @test Capillary._gradient_beta1(linop, z) ≈ expected rtol=1e-14
            println("β₁ z=$z relative error=$err")
        end
    finally
        finalize(ru._handle)
    end
end

function check_argon_gradient(multiple)
    with_backend_defaults() do
        distance, dt = 0.5, 0.01
        Z = multiple ? [0.0, 0.15, 0.35, distance] : [0.0, distance]
        P = multiple ? [0.5, 3.0, 1.5, 5.0] : [0.5, 5.0]
        endpoints = (first(P), last(P))
        pressure = multiple ? (Z, P) : endpoints
        fixture(p; kerr=true) = gradient_case(:Ar, distance, p; kerr,
            λlims=(200e-9, 4e-6), trange=1e-12, energy=1e-6, τfwhm=30e-15)
        case = fixture(pressure)
        @test case.linop.Z == Z && case.linop.P == P
        core, _ = multiple ? Capillary.gradient(:Ar, Z, P) :
                             Capillary.gradient(:Ar, distance, endpoints...)
        @test core.pfun isa (multiple ? Capillary.MultiPointGradient : Capillary.TwoPointGradient)
        @test core.pfun.(Z) ≈ P rtol=1e-14
        positions = multiple ? (0.0, 0.05, 0.15, 0.2, 0.35, 0.4, 0.49, distance) :
                               (0.0, 0.0025, 0.01, 0.25, 0.49, distance)
        check_beta1(case, core, (-dt, positions..., distance + dt))
        profile_step(case, dt, 1e-9; fixed=true)
        profile_step(case, dt, 1e-10; retry=1e-5)

        # The native analytic derivative and Julia finite difference differ
        # even in pure linear propagation (BETA1_ANALYTIC.md).
        @testset "Variable pressure and constant-fill control" begin
            result = compare_profile(case, fixture(last(P)), dt; rtol=1e-6)
            if multiple
                direct = profile_reference(fixture(endpoints), dt)
                check_effect(result.native, result.oracle, direct, 1e-6)
            end
            linear = fixture(pressure; kerr=false)
            @test linear.input == case.input
            opts = (; min_dt=dt, max_dt=dt)
            jl = RK45.PreconStepper(linear.rhs, linear.linop, copy(linear.input), 0.0, dt; opts...)
            ru = RK45.RustNativeStepper(linear.rhs, linear.linop, copy(linear.input), 0.0, dt;
                                        flength=distance, opts...)
            try
                check_step!(jl, ru; rtol=1e-9)
                baseline = check_solve!(jl, ru, distance)
                check_effect(result.native, result.oracle, baseline.oracle, 1e-6)
            finally
                finalize(ru._handle)
            end
        end
    end
end
