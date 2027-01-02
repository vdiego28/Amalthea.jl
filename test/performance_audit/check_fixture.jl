#!/usr/bin/env julia

using Amalthea
import LinearAlgebra: norm

Amalthea.set_fftw_mode(Symbol(get(ENV, "AMALTHEA_AUDIT_FFTW_MODE", "estimate")))
Amalthea.set_fftw_threads(1)

include(joinpath(@__DIR__, "fixtures.jl"))

length(ARGS) in (1, 2) || error("usage: check_fixture.jl FIXTURE_ID [small|medium|large]")
fixture_id = ARGS[1]
fixture_size = length(ARGS) == 2 ? Symbol(ARGS[2]) : :small
fixture_id in available_fixture_ids() || error("unknown fixture $fixture_id")

function relative_error(actual, expected)
    size(actual) == size(expected) || error("field shape mismatch")
    denominator = norm(expected)
    isfinite(denominator) && denominator > 0 || error("invalid reference field")
    delta = norm(actual - expected) / denominator
    isfinite(delta) || error("nonfinite relative error")
    delta
end

function make_stepper(fixture, backend::Symbol)
    kwargs = (; rtol=1e-6, atol=1e-10, max_dt=fixture.dt, min_dt=fixture.dt)
    if backend === :julia
        return RK45.PreconStepper(
            fixture.transform, fixture.linop, copy(fixture.Eω), 0.0, fixture.dt; kwargs...)
    elseif backend === :rust
        rust_kwargs = hasproperty(fixture, :requires_flength) && fixture.requires_flength ?
            (; kwargs..., flength=fixture.flength) : kwargs
        stepper = withenv("AMALTHEA_NATIVE_GPU" => "off",
                          "AMALTHEA_USE_RUST_CUDA_NATIVE" => "0",
                          "AMALTHEA_USE_RUST_IONISATION" => "1") do
            RK45.RustNativeStepper(
                fixture.transform, fixture.linop, copy(fixture.Eω), 0.0, fixture.dt;
                rust_kwargs..., native_threads=1)
        end
        RK45._native_backend(stepper) === :cpu || error("fixture selected non-CPU backend")
        return stepper
    end
    error("unknown backend $backend")
end

# Construct each backend independently. In particular a cached native
# ionisation rate must not serve as its own oracle.
function checked_run(id, scale, backend; feature_enabled=true)
    flag = backend === :rust ? "1" : "0"
    withenv("AMALTHEA_USE_RUST_NATIVE" => flag, "AMALTHEA_USE_RUST_IONISATION" => flag,
            "AMALTHEA_USE_RUST_RAMAN" => "0", "AMALTHEA_USE_RUST_QDHT" => "0",
            "AMALTHEA_USE_RUST_DISPERSION" => "0") do
        fixture = apply_audit_overrides!(build_fixture(Amalthea, id, scale; feature_enabled))
        fixture.id == id || error("fixture identity mismatch")
        if occursin("full", id)
            fixture.transform.full || error("missing full representation")
        end
        if occursin("vector", id)
            fixture.transform.ts.npol == 2 || error("missing vector projection")
        end
        # Reuse the first accepted state as the beginning of this trajectory.
        # The old adaptive trial could reject on both sides and compare the input.
        stepper = make_stepper(fixture, backend)
        try
            RK45.step!(stepper) || error("rejected fixed step")
            stepper.t == 0 && stepper.tn == fixture.dt || error("fixed step did not advance")
            isfinite(stepper.err) || error("nonfinite step estimate")
            first = copy(stepper.yn)
            if feature_enabled
                relative_error(first, fixture.Eω) > 0 || error("unchanged first step")
            end
            RK45.solve(stepper, fixture.flength; status_period=Inf)
            stepper.ok && stepper.t <= fixture.flength < stepper.tn ||
                error("fixed solve missed the endpoint")
            requested = copy(RK45.interpolate(stepper, fixture.flength))
            terminal = copy(stepper.yn)
            all(x -> 0 < norm(x) < Inf, (first, requested, terminal)) ||
                error("invalid propagated field")
            return (; first, terminal, requested, tn=stepper.tn, geometry=fixture.geometry,
                    grid_kind=fixture.grid_kind)
        finally
            backend === :rust && finalize(stepper._handle)
        end
    end
end

oracle = checked_run(fixture_id, fixture_size, :julia)
GC.gc()
native = checked_run(fixture_id, fixture_size, :rust)
GC.gc()
oracle.tn == native.tn || error("terminal positions differ")
single_rel = relative_error(native.first, oracle.first)
single_tolerance = fixture_id == "modeavg_env_raman_sdo" ? 1e-6 :
                   fixture_id == "modal_real_tapered" ? 1e-9 :
                   occursin("raman", fixture_id) ? 2e-7 :
                   occursin("zdependent", fixture_id) ? 1e-9 :
                   oracle.geometry === :modal ? 1e-10 : 1e-12
# Keep the raw-state check and require the interpolated requested distance too.
accepted_rel = relative_error(native.terminal, oracle.terminal)
requested_rel = relative_error(native.requested, oracle.requested)
solve_rel = max(accepted_rel, requested_rel)
control = checked_run(fixture_id, fixture_size, :julia; feature_enabled=false)
oracle.tn == control.tn || error("control ended at a different position")
effect_rel = relative_error(control.requested, oracle.requested)
separation = relative_error(control.requested, native.requested)

if occursin("vector", fixture_id)
    # A cylindrically symmetric single mode is rotationally invariant, so a
    # full solve at phi=0 versus phi=pi/4 can be identical even though the
    # vector cross terms are nonzero. Probe the exact Julia-oracle response
    # formula with both components populated and compare it with uncoupled
    # scalar Kerr; this is the discriminating physical effect.
    if oracle.grid_kind === :real
        field = [1.0 2.0; -0.5 0.75]
        coupled = zeros(Base.size(field))
        uncoupled = zeros(Base.size(field))
        Amalthea.Nonlinear.KerrVector!(coupled, field, 1.0)
        for column in axes(field, 2)
            Amalthea.Nonlinear.KerrScalar!(
                view(uncoupled, :, column), view(field, :, column), 1.0)
        end
    else
        field = ComplexF64[1.0+0.5im 2.0-0.25im; -0.5+0.2im 0.75+0.4im]
        coupled = zeros(ComplexF64, Base.size(field))
        uncoupled = zeros(ComplexF64, Base.size(field))
        Amalthea.Nonlinear.KerrVectorEnv!(coupled, field, 1.0)
        for column in axes(field, 2)
            Amalthea.Nonlinear.KerrScalarEnv!(
                view(uncoupled, :, column), view(field, :, column), 1.0)
        end
    end
    relative_error(coupled, uncoupled) > 1e-6 || error("vector cross terms inactive")
end
# Weak radial signals can be smaller than the general 1e-6 ceiling.
# Leave a factor of four between the feature and a passing field error.
solve_tolerance = min(1e-6, effect_rel / 4)
effect_tolerance = max(solve_tolerance, occursin("shotnoise", fixture_id) ? 0.0 : 1e-8)
println("fixture=", fixture_id)
println("size=", fixture_size)
println("field_length=", length(oracle.first))
println("single_step_relative_error=", single_rel)
println("single_step_tolerance=", single_tolerance)
println("accepted_relative_error=", accepted_rel)
println("requested_relative_error=", requested_rel)
println("fixed_solve_relative_error=", solve_rel)
println("fixed_solve_tolerance=", solve_tolerance)
println("feature_effect_relative=", effect_rel)
println("feature_effect_tolerance=", effect_tolerance)
println("native_separation=", separation)
println("backend=cpu")

single_rel < single_tolerance || error(
    "single-step error $single_rel exceeds $single_tolerance")

min(effect_rel, separation) > effect_tolerance || error(
    "feature effect $effect_rel or native separation $separation below $effect_tolerance")
solve_rel < solve_tolerance || error(
    "fixed-solve error $solve_rel exceeds $solve_tolerance")
