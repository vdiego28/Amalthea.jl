# docs/dev/BACKLOG.md Phase G.3 — "CI benchmark job: track the Phase C benchmark
# over time so native-path regressions (like §3.2) show up as perf cliffs,
# not silence."
#
# Run standalone (not part of the @testitem suite — a wall-clock number
# needs its own dedicated, uncontended CI job, not a shared test-matrix
# runner): `julia --project test/benchmark_native_default.jl`. Writes
# `test/benchmark_result.json` in `benchmark-action/github-action-benchmark`'s
# `customSmallerIsBetter` format, published/tracked by the "Native-path
# benchmark" CI job (.github/workflows/run_tests.yml) so a regression shows
# up in the published series. Main pushes also compare both revisions on one VM.
#
# Two independent checks, deliberately separated:
#   1. Stepper *selection*: `prop_capillary` with no environment toggles set
#      (the fork's flagship out-of-the-box config) must pick
#      `RK45.RustNativeStepper` — this is the actual Phase C / REVIEW.md
#      §3.2 bug (silent fallback to the Julia stepper). Hard `@assert`:
#      this must never regress, on any hardware, so it is not left to the
#      noisy timing comparison below.
#   2. Stepper *speed*: native's own per-step wall time for a fixed-dt,
#      fixed-step-count run (no adaptive step-size confound — two
#      independently-adaptive full solves can take different step-count
#      paths and are not a stable basis for comparison; see PORT_LOG
#      2026-07-01 on the adaptive PI controller's FP-noise sensitivity).
#      This is tracked as an absolute number over time, not a ratio against
#      the Julia stepper: an empirical check on 2026-07-05 found the
#      native-vs-Julia wall-time ratio too hardware-dependent to hardcode a
#      pass/fail threshold on (measured *slower* than Julia's PreconStepper
#      on one dev machine for this workload, despite PORT_LOG's ~3.5x
#      full-`prop_capillary` figure) — trend-relative alerting on native's
#      own time avoids baking in an assumption that didn't reproduce.

using Amalthea
import FFTW, Libdl
import LinearAlgebra: norm
import Random: MersenneTwister
import Amalthea: Interface, set_fftw_mode
using Amalthea.RK45: PreconStepper, RustNativeStepper, step!
import Logging: with_logger, NullLogger
import Printf: @sprintf

set_fftw_mode(:estimate)
FFTW.set_num_threads(1)

function main(destination)
    root = dirname(Base.active_project())
    libpath = RK45._LIBAMALTHEA_RK45
    expected = joinpath(root, "amalthea", "target", "release", "libamalthea." * Libdl.dlext)
    Sys.iswindows() && (expected = joinpath(dirname(expected), "amalthea.dll"))
    @assert realpath(pathof(Amalthea)) == realpath(joinpath(root, "src", "Amalthea.jl"))
    @assert realpath(libpath) == realpath(expected)
    @show Sys.CPU_NAME VERSION Threads.nthreads() FFTW.version FFTW.get_num_threads() libpath

    radius = 125e-6
    flength = 0.03
    gas = :He
    pressure = 1.0
    λ0 = 800e-9
    λlims = (200e-9, 4e-6)
    trange = 1e-12

    # ── Check 1: stepper selection (the actual Phase C bug) ─────────────────
    RK45._LAST_STEPPER_TYPE[] = nothing
    with_logger(NullLogger()) do
        prop_capillary(radius, flength, gas, pressure;
                        λ0, λlims, trange, energy=1e-6, τfwhm=30e-15, saveN=2, rng=MersenneTwister(0))
    end
    selected = RK45._LAST_STEPPER_TYPE[]
    @assert selected isa Type && selected <: RustNativeStepper "Default " *
        "field-resolved prop_capillary (no env toggles) did not select " *
        "RustNativeStepper — this is the Phase C / REVIEW.md §3.2 " *
        "silent-fallback regression."
    @assert realpath(expected) in realpath.(filter(isfile, Libdl.dllist()))
    println("Stepper selection OK: default workload uses RustNativeStepper.")

    # ── Check 2: native's own per-step wall time, fixed-dt (stable number) ──
    kw = (; λ0, λlims, trange, raman=false, plasma=true, kerr=true,
           shotnoise=false, energy=1e-6, τfwhm=30e-15)
    function fixture()
        with_logger(NullLogger()) do
            Interface.prop_capillary_args(radius, flength, gas, pressure; kw...)
        end
    end
    Eω, _, linop, transform, _, _ = fixture()
    reference, _, linear, rhs, _, _ = withenv(
        "AMALTHEA_USE_RUST_NATIVE" => "0", "AMALTHEA_USE_RUST_IONISATION" => "0",
        "AMALTHEA_USE_RUST_DISPERSION" => "0") do
        fixture()
    end
    @assert reference == Eω && linear == linop
    # This low-field workload exercises PPT dispatch. The high-energy
    # density-factor control lives in test_native_phase2.jl.
    rate(t) = only(r.ratefunc for r in t.resp if r isa Nonlinear.PlasmaCumtrapz)
    @assert !isnothing(rate(transform).rust_handle)
    @assert isnothing(rate(rhs).rust_handle)

    # Each trial starts with the same field. Continuing a previous trial
    # changes the nonlinear phase and can leave the fitted PPT range.
    # Rust rate tests separately check the clamp and nonfinite inputs.
    dt = 0.0002
    nsteps = 50
    ntrials = 5

    opts = (; rtol=1e-6, atol=1e-10, max_dt=dt, min_dt=dt)
    new_stepper() = RustNativeStepper(transform, linop, copy(Eω), 0.0, dt; opts...)
    warmup = new_stepper()
    @assert RK45._native_backend(warmup) === :cpu
    @assert step!(warmup)
    oracle = PreconStepper(rhs, linear, copy(reference), 0.0, dt; opts...)
    @assert step!(oracle)
    first_error = norm(warmup.yn - oracle.yn) / norm(oracle.yn)
    finalize(warmup._handle)
    @assert first_error < 1e-13
    for _ in 2:nsteps
        @assert step!(oracle)
    end
    @assert oracle.tn ≈ nsteps * dt
    kerr_effect = norm(oracle.yn - Eω .* exp.(linear .* oracle.tn)) / norm(Eω)
    @show kerr_effect
    @assert kerr_effect > 1e-6
    @show first_error

    trials = Float64[]
    for _ in 1:ntrials
        s_ru = new_stepper()
        @assert RK45._native_backend(s_ru) === :cpu
        t = @elapsed for _ in 1:nsteps
            step!(s_ru)
        end
        # A rejected or empty loop must never produce a fast timing.
        @assert s_ru.ok && s_ru.tn ≈ nsteps * dt
        final_error = norm(s_ru.yn - oracle.yn) / norm(oracle.yn)
        @assert final_error < 1e-6
        finalize(s_ru._handle)
        @show final_error
        push!(trials, t)
    end
    @show trials
    @assert all(t -> isfinite(t) && t > 0, trials)
    per_step_ms = minimum(trials) / nsteps * 1000

    println("Native mode-avg+plasma per-step time (best of $ntrials trials, ",
            "$nsteps steps each): ", per_step_ms, " ms")

    # customSmallerIsBetter format: a JSON array of {"name","unit","value"}.
    # Hand-rolled (no JSON dependency needed for one fixed-shape record).
    json = @sprintf(
        """[{"name": "native mode-avg+plasma per-step (fixed dt)", "unit": "ms/step", "value": %.6f}]""",
        per_step_ms)
    write(destination, json)
end

main(get(ARGS, 1, joinpath(@__DIR__, "benchmark_result.json")))
