# Shared numerical controls for the resident CPU stepper. Construct fixtures
# with backend overrides cleared (and independent PPT rate handles when used).
include("backend_controls.jl")
import LinearAlgebra: norm

relative_error(actual, reference) = norm(actual - reference) / norm(reference)

function check_step!(jl, ru; rtol=1e-13, backend=:cpu)
    @test RK45._native_backend(ru) === backend
    start = copy(jl.yn)
    @test start ≈ ru.yn rtol=rtol
    @test RK45.step!(jl)
    @test RK45.step!(ru)
    @test jl.t == ru.t < jl.tn == ru.tn
    @test all(isfinite, (jl.err, ru.err, jl.dtn, ru.dtn))
    @test relative_error(jl.yn, start) > rtol
    delta = relative_error(ru.yn, jl.yn)
    @test delta < rtol
    println("Accepted step rel=$delta")
    return delta
end

# solve runs until the first accepted point strictly beyond the requested
# distance. Retain coverage of the accepted state as well as the actual end.
function field_at!(stepper, distance)
    RK45.solve(stepper, distance; status_period=Inf)
    @test stepper.ok && stepper.t <= distance < stepper.tn
    field = copy(RK45.interpolate(stepper, distance))
    @test all(isfinite, field) && norm(field) > 0
    return field
end

function check_solve!(jl, ru, distance; rtol=1e-6, backend=:cpu)
    @test RK45._native_backend(ru) === backend
    start = copy(jl.yn)
    @test start ≈ ru.yn rtol=rtol
    oracle = field_at!(jl, distance)
    native = field_at!(ru, distance)
    @test jl.t == ru.t && jl.tn == ru.tn
    @test size(oracle) == size(native) == size(start)
    @test relative_error(oracle, start) > rtol
    accepted_err = relative_error(ru.yn, jl.yn)
    end_err = relative_error(native, oracle)
    @test accepted_err < rtol
    @test end_err < rtol
    println("Accepted field rel=$accepted_err, requested distance rel=$end_err")
    return (; oracle, native, accepted_err, end_err)
end

function check_effect(actual, oracle, control, minimum)
    effect = relative_error(oracle, control)
    separation = relative_error(actual, control)
    println("Julia feature effect=$effect, native separation=$separation")
    @test isfinite(effect) && effect > minimum
    @test isfinite(separation) && separation > minimum
    return effect
end

# Identical input, grid and step size on both sides. For Kerr alone use
# exp(Lz) as the independent no-response field. A different reference RHS
# can also isolate one term in a multi-response calculation.
function compare_fixed(transform, linop, input, distance, dt;
                       oracle_rhs=transform, control=nothing, rtol=1e-6,
                       effect_floor=rtol, step_rtol=1e-13, native_kwargs=(;),
                       adaptive_step=false, retry=nothing, controller_rtol=1e-8)
    fixed = (; min_dt=dt, max_dt=dt)
    julia_stepper(rhs, opts=fixed) = RK45.PreconStepper(rhs, linop, copy(input), 0.0, dt; opts...)
    native_stepper(opts=fixed) = RK45.RustNativeStepper(transform, linop, copy(input), 0.0, dt;
                                                       opts..., native_kwargs...)
    @test effect_floor >= rtol
    step_options = adaptive_step ? (;) : fixed
    jl = julia_stepper(oracle_rhs, step_options)
    ru = native_stepper(step_options)
    try
        if isnothing(retry)
            check_step!(jl, ru; rtol=step_rtol)
        else
            check_rejected_retry!(jl, ru, retry; rtol=step_rtol, controller_rtol)
        end
    finally
        finalize(ru._handle)
    end
    jl = julia_stepper(oracle_rhs)
    ru = native_stepper()
    try
        result = check_solve!(jl, ru, distance; rtol)
        inactive = if isnothing(control)
            input .* exp.(linop .* distance)
        else
            field_at!(julia_stepper(control), distance)
        end
        check_effect(result.native, result.oracle, inactive, effect_floor)
        return result
    finally
        finalize(ru._handle)
    end
end

# These native CPU loops divide independent columns, nodes or FFTs.
# Require exact agreement at both observation points, including signed zero.
function compare_threads(transform, linop, input, distance, dt;
                         oracle_rhs=transform, rtol=1e-9, gc_cycles=0, control=nothing)
    options = (; min_dt=dt, max_dt=dt)
    make_native(n) = RK45.RustNativeStepper(transform, linop, copy(input), 0.0, dt;
                                             options..., native_threads=n)
    jl = RK45.PreconStepper(oracle_rhs, linop, copy(input), 0.0, dt; options...)
    s = make_native(1)
    reference, accepted = try
        result = check_solve!(jl, s, distance; rtol)
        inactive = if isnothing(control)
            input .* exp.(linop .* distance)
        else
            field_at!(RK45.PreconStepper(control, linop, copy(input), 0.0, dt; options...), distance)
        end
        check_effect(result.native, result.oracle, inactive, rtol)
        result.native, copy(s.yn)
    finally
        finalize(s._handle)
    end
    # Cycle 0 is the four-worker parity check. The additional cycles
    # alternate between one and four workers with forced garbage collection.
    @testset "Cycle $i" for i in 0:gc_cycles
        other = make_native(iseven(i) ? 4 : 1)
        try
            i > 0 && GC.gc()
            @test RK45._native_backend(other) === :cpu
            endpoint = field_at!(other, distance)
            i > 0 && GC.gc()
            @test other.tn == s.tn
            @test isequal(other.yn, accepted)
            @test isequal(endpoint, reference)
        finally
            finalize(other._handle)
        end
    end
end

# Vary only the profile. A separate linear solve can hold dispersion
# fixed when the response (e.g. the projected Kerr term) is the control.
function profile_reference(case, dt; rhs=case.rhs)
    s = RK45.PreconStepper(rhs, case.linop, copy(case.input), 0.0, dt; min_dt=dt, max_dt=dt)
    return field_at!(s, case.grid.zmax)
end

function check_rejected_retry!(jl, ru, retry; rtol=1e-10, controller_rtol=1e-8)
    start, dt = copy(jl.yn), jl.dtn
    @test !RK45.step!(jl)
    @test !RK45.step!(ru)
    @test jl.yn == ru.yn == start
    @test jl.tn == ru.tn == 0.0
    @test 1 < jl.err < Inf
    @test jl.err ≈ ru.err rtol=controller_rtol
    @test jl.errlast ≈ ru.errlast rtol=controller_rtol
    @test 0 < jl.dtn < dt
    @test jl.dtn ≈ ru.dtn rtol=controller_rtol
    # Round-off can change the controller's proposed time. Restart from
    # the rejected state at an identical, independently acceptable step.
    jl.dtn = ru.dtn = retry
    check_step!(jl, ru; rtol)
end

function profile_step(case, dt, rtol; fixed=false, retry=nothing)
    (; rhs, linop, input, grid) = case
    opts = fixed ? (; min_dt=dt, max_dt=dt) : (;)
    jl = RK45.PreconStepper(rhs, linop, copy(input), 0.0, dt; opts...)
    ru = RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, dt; flength=grid.zmax, opts...)
    try
        if isnothing(retry)
            check_step!(jl, ru; rtol)
        else
            check_rejected_retry!(jl, ru, retry; rtol)
        end
    finally
        finalize(ru._handle)
    end
end

function native_operator(ru, z)
    op = fill!(similar(ru.yn), NaN)
    rc = GC.@preserve ru ccall((:native_debug_linop_at, RK45._LIBAMALTHEA_RK45),
        Cint, (Ptr{Cvoid}, Float64, Ptr{ComplexF64}, Csize_t),
        ru._handle.ptr, z, op, length(op))
    @test rc == 0
    return op
end

function check_spatial_interpolation(case; rtol)
    (; rhs, linop, input, grid, dt) = case
    @testset "Dense order $(locextrap ? 5 : 4)" for locextrap in (false, true)
        opts = (; min_dt=dt, max_dt=dt, locextrap)
        jl = RK45.PreconStepper(rhs, linop, copy(input), 0.0, dt; opts...)
        ru = RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, dt; flength=grid.zmax, opts...)
        try
            check_step!(jl, ru; rtol)
            accepted = copy(ru.yn)
            # The quartic used to inherit the accepted endpoint operator,
            # the quintic the extra stage at 2/5. Query out of order.
            q = 0.8dt
            first_field = copy(RK45.interpolate(ru, q))
            target = copy(RK45.interpolate(jl, q))
            stale, current = similar(input), similar(input)
            linop(stale, locextrap ? 0.4dt : dt)
            linop(current, q)
            @test relative_error(target .* exp.((stale .- current) .* q), target) > 1e-6
            @test relative_error(first_field, target) < rtol
            errors = Float64[]
            for z in (jl.t, nextfloat(jl.t), prevfloat(jl.tn), jl.tn, 0.4dt, q)
                got = RK45.interpolate(ru, z)
                push!(errors, relative_error(got, RK45.interpolate(jl, z)))
                z == q && @test got == first_field
            end
            println("Maximum dense error=$(maximum(errors))")
            @test maximum(errors) < rtol
            # Exercise the getter independently of the last interpolant.
            @test relative_error(native_operator(ru, locextrap ? 0.4dt : dt), stale) < rtol
            @test relative_error(native_operator(ru, q), current) < rtol
            @test ru.yn == accepted
            check_step!(jl, ru; rtol)
        finally
            finalize(ru._handle)
        end
    end
end

function compare_profile(case, control, dt; rtol=1e-6, effect_floor=rtol)
    (; rhs, linop, input, grid) = case
    @test case.input == control.input && grid.zmax == control.grid.zmax
    @test effect_floor >= rtol
    opts = (; min_dt=dt, max_dt=dt)
    jl = RK45.PreconStepper(rhs, linop, copy(input), 0.0, dt; opts...)
    ru = RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, dt; flength=grid.zmax, opts...)
    try
        result = check_solve!(jl, ru, grid.zmax; rtol)
        baseline = profile_reference(control, dt)
        check_effect(result.native, result.oracle, baseline, effect_floor)
        return result
    finally
        finalize(ru._handle)
    end
end

zero_response!(out, input, z) = fill!(out, 0)
