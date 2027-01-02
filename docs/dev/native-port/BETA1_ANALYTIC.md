# β1(z) as an exact closed form (Phase 7)

The graded-core capillary needs the group-velocity term `β1(z)` at
each propagation step. For the two-point and multipoint pressure
profiles, both `Capillary._gradient_beta1` and the native solver use
the chain rule below. The material and waveguide derivatives come
from high-precision setup. This avoids cancellation in an adaptive
Float64 finite difference of the full propagation constant.

The comparisons in this note record the original Phase 7 implementation.
Generic Julia dispersion, including custom profile closures, still uses
finite differences. For the current comparison against a 1024-bit
derivative see [numerical admission](PLANS.md#69-numerical-admission-of-cpu-workloads)
and `test/native_gradient.jl`.

**Cladding correction.** The old full-β check and the separated
derivative both evaluated the silica spline through Float64 basis
buffers. Tiny displacements could produce identical values in both
calculations. `Maths.RealBSpline` now uses BigFloat buffers for
BigFloat arguments. This changes the derivative of the existing
fit without changing ordinary Float64 queries. Earlier convergence
results below predate this correction. Check the slope against
the derivative of the fitted spline as well as varying precision.

The [standalone Python calculation](PLANS.md#independent-python-pressure-frame)
uses a complex step in the gas fit and differentiates the two
silica splines independently. Writing D for ω d/dω, b for 1/(ka)
and v for the wall parameter, D(−ivb) = −ib(Dv − v). In the full
model W = (ub)²(1 − ivb)². In the reduced model the last factor
is 1/2 − ivb with loss and 1/2 without it. The real part of
(n + Dn)/c gives the frame, with n and Dn from the same model.

## 1. Generic Julia dispersion

`β1(z) = Modes.dispersion(mode, 1, ω0; z=z)`, defined in `src/Modes.jl`:

```julia
β(m, ω; z=0.0) = ω/c * real(neff(m, ω, z=z))
dispersion(m, order, ω; z=0.0) = Maths.derivative(ω -> β(m, ω, z=z), ω, order)
```

`Maths.derivative` (`src/Maths.jl:25-32`) calls
`FiniteDifferences.central_fdm(7, 1, adapt=1)` — a 7-point adaptive-step
central difference. Adaptive FD picks a step size `h` balancing two
competing errors: truncation error (`O(h^6)` for this stencil, shrinks as
`h→0`) against floating-point rounding error in evaluating `β` at nearby
points (grows as `h→0`, since `β(ω+h) - β(ω-h)` is a difference of two
close-in-value `Float64`s). The adaptive algorithm picks a near-optimal
`h`, but "near-optimal" for `Float64` inputs still leaves a real residual —
measured here at **~1e-12 relative** against the true derivative (obtained
by re-running the identical `Maths.derivative` call with a `BigFloat`
argument instead of `Float64`, which removes the rounding side of the
tradeoff entirely and lets the adaptive algorithm shrink `h` much further).
This is *not* random noise — re-evaluating at the same `z` gives the same
answer — but it is a genuine, non-zero gap between "what Julia's `dispersion`
returns" and "the true derivative of `β`."

An earlier version of Phase 7 (superseded) tried to make Rust's β1(z) agree
with Julia's `dispersion` by sampling it at many `z` and fitting a spline
(`(dens(z), β1(z))` pairs). That approach chased the wrong target for a
subtler reason than the ~1e-12 floor above: a spline fit *validated and
converged against Julia's noisy samples* is not the same thing as *matching
the true derivative*, and — more concretely — the validation loop kept
finding new failing intervals no matter how many samples were added,
because it was trying to resolve FD sampling artifacts with a smooth
interpolant. See `PORT_LOG.md`'s Phase 7 entries for the two dead-end
designs (z-domain LUT, pressure-domain LUT) that were tried and abandoned
before this analytic approach.

## 2. Why the closed form needs only 4 constants

For the two-point-gradient, constant-radius `MarcatiliMode` `Capillary.gradient`
builds:

```
εco(ω; z) - 1 = γ(λ(ω)) · dens(z)      # separable: fixed per-ω array × scalar
nwg(ω)                                  # z-independent (constant core radius)
neff(ω; z) = combine(εco(ω;z), nwg(ω))  # sqrt(εco-nwg)  [:full]  or  1+(εco-1)/2-nwg  [:reduced]
```

`β1(z) = d/dω[ω/c·Re(neff(ω,z))]|_{ω0}`. Differentiating the `:full` combine
by the chain rule (holding `z`, i.e. `dens(z)`, fixed):

```
neff0(z)  = sqrt(εco(ω0;z) - nwg(ω0))
dneff0(z) = (dεco/dω|_{ω0} - dnwg/dω|_{ω0}) / (2 · neff0(z))
          = (dγ0 · dens(z) - dnwg0) / (2 · neff0(z))
β1(z)     = [Re(neff0(z)) + ω0 · Re(dneff0(z))] / c
```

(`:reduced` is the same but linear, no `sqrt`: `neff0 = 1 + (εco0-1)/2 -
nwg0`, `dneff0 = dεco0/2 - dnwg0`.)

Everything that depends on `z` funnels through the single scalar `dens(z)`
(already transferred exactly via `HermiteSpline`, see `MATH.md` §3.5). The
four remaining quantities —

- `γ0 = γ(λ(ω0))`
- `dγ0 = dγ/dω|_{ω0}`
- `nwg0 = nwg(ω0)` (complex)
- `dnwg0 = dnwg/dω|_{ω0}` (complex)

— are **z-independent constants**, computed once at `RustNativeStepper`
construction (`Capillary.jl`'s `make_linop` specialization) and shipped over
FFI as 7 `f64`s (`ω0, γ0, dγ0, Re(nwg0), Im(nwg0), Re(dnwg0), Im(dnwg0)`).
`NativeSim::ensure_linop_at` (`amalthea/src/native.rs`) then computes
`β1(z)` in ~6 lines using these constants and the `dens` it already computes
for the linop — no LUT, no spline, no per-z Julia round-trip.

## 3. Computing the constants: BigFloat differentiation, not hand-derived symbolics

`γ` (gas Sellmeier) and `cladn`/`nwg` (glass Sellmeier + Bessel-root
geometry) are **opaque Julia closures** — `PhysData.sellmeier_gas(gas)`
returns a closure over that gas's specific coefficients (2 or 3 rational
terms, or a user-registered material with an arbitrary number of terms).
Hand-deriving `dγ/dω` symbolically would mean special-casing every gas/glass
combination Luna supports, and silently producing a wrong answer for any
material added later without a matching hand-derived update.

Instead, `dγ0`/`dnwg0` are computed via Julia's *own* differentiation
machinery — `Maths.derivative` — but fed a `BigFloat` argument:

```julia
γ_of_ω(ω) = γ(wlfreq(ω)*1e6)
dγ0 = Float64(Maths.derivative(γ_of_ω, BigFloat(ω0), 1))
```

This is the same adaptive-FD algorithm Julia already trusts for
`dispersion`, just with the rounding side of its truncation/rounding
tradeoff pushed far below `Float64` epsilon by the wider input type — so the
adaptive step-size search can shrink `h` until truncation error alone
dominates, landing far closer to the true derivative than the `Float64` call
does. It works unchanged for **any** gas or glass closure, generically,
with no coupling to which material was chosen.

## 4. Verification

Three independent checks, each isolating a different possible failure mode:

1. **Analytic (4-constant) vs Julia's own `dispersion` (Float64 FD)** — at
   several `z` across a representative `Capillary.gradient(:Ar, 0.5, 0.5,
   5.0)` config: relative agreement **~1.86e-11**, essentially constant
   across `z` (confirms it's a systematic offset, not noise varying with
   density).
2. **Full BigFloat derivative of the whole `β(ω,z)` formula (ground truth)
   vs Julia's `dispersion`** — same config: relative agreement **~1.7e-12**.
   This is the load-bearing check: it proves the ~1e-11 gap in (1) is
   *Julia's* FD imprecision (plus a small residual from decomposing the
   derivative into 2 separately-BigFloat-differentiated pieces rather than
   1 combined one — itself negligible, ~1e-11), not an error in Rust's
   closed form.
3. **Rust's resident `ensure_linop_at` β1(z) (via the `native_debug_beta1_at`
   FFI, used by `test_native_zdep_linop.jl`) vs Julia's `dispersion`** — same
   ~1.86e-11 agreement as (1), confirming the FFI-transferred constants and
   Rust arithmetic reproduce the Julia-side analytic computation exactly (no
   transcription bug in the 7-constant handoff).

## 5. The tolerance tradeoff this creates

Every phase before this one is a **faithful port**: Rust reproduces
whatever Julia computes, bit-for-bit or to FFTW-summation-order precision.
Phase 7's β1 is the first case where Rust **deliberately computes something
different from, and more accurate than, what Julia computes** — by
replacing Julia's finite-difference approximation with the true analytic
derivative. The consequence: Rust vs Julia full-solve equivalence no longer
converges to Julia's own floor as the LUT-based design did.

Concretely, for a broadband test config (`λlims=(200e-9,4e-6)`,
`flength=0.5`, two-point gradient `p0=0.5,p1=5.0` bar, `:Ar`): the
point-wise linop comparison against Julia is ~1e-6 to 1e-7 (worse near
`z=0`, the low-pressure end), and a fixed-step full-solve comparison is
~2.7e-7 — both *larger* than an earlier (superseded) LUT design's ~1e-8,
which directly interpolated Julia's own sampled FD output rather than the
true derivative, but far smaller than what an earlier version of this
section reported (see the precision-bug postmortem below).

This was checked, not assumed, to be the β1 difference and nothing else:
re-running the same fixed-step full-solve with `kerr=false` (pure linear
propagation, the only Rust-vs-Julia moving part left is `β1(z)`) gives the
**same** magnitude, growing linearly with propagated distance — i.e.
a small but *coherent* (same sign, same magnitude at every z) offset in
`β1`, multiplied by `ω` (up to ~1e16 rad/s for this config's bandwidth) and
integrated over the full propagation length, accumulates into a
macroscopic phase difference. A **random** per-z error of the same size
would mostly average out over many steps; a **systematic** one does not.
Narrower bandwidth or a shorter fibre will show a proportionally smaller
number.

**This is the intended tradeoff, not a regression to chase down**: Phase 7
was changed, on request, from "reproduce Julia's `dispersion` value" to
"compute the true β1(z)". The honest cost is that Rust-vs-Julia parity
numbers for this phase are measured at ~1e-4–1e-7 (still far smaller than
the physics itself cares about) rather than ~1e-8, and they will not shrink
by tuning anything in Rust — only by improving Julia's own `dispersion`
(out of scope here) or by testing a narrower-bandwidth config. See
`TESTING.md` for how the test suite documents and gates this tier.

## 6. Postmortem: a real precision bug inflated this ~500x for small-core configs

Phase 8's full-suite run surfaced `test_gradient.jl` (a 13 μm core, vs. this
document's 125 μm reference config) failing at a much larger discrepancy
than this tier — initially assumed to be the same "deliberately more
accurate" divergence, just amplified by the smaller core's larger waveguide
term, and the test's tolerance was widened to accommodate it (`< 0.15`).
That assumption was wrong, and was caught by an independent check before
shipping: differentiating `β(ω,z)` directly at increasing BigFloat
precision (`central_fdm(N,1)` for `N = 7..15`, at 256-bit precision) landed
tightly on a single value, and a *separate* direct high-precision check
(512+ bit `Maths.derivative`) converged to the same value — both disagreeing
with the shipped Rust value by ~3e-7 relative, ~500x worse than this
document's own ~1e-4–1e-6 tier.

Root cause: `Capillary.jl`'s `dγ0`/`dnwg0` constants (§2, §3 above) are
computed via `Maths.derivative(f, BigFloat(ω0), 1)` at Julia's **ambient
default** BigFloat precision (256 bits). For the `neff_wg` closure
(Bessel-root waveguide term) at small core radius, the adaptive-FD step
search inside `Maths.derivative` does not converge at 256 bits — confirmed
by rerunning the identical call at 512, 1024, 2048, and 4096 bits: 256 bits
gives a value that differs from 512+ bits (which all agree to the last
digit) by ~5.5e-4 relative. This is *not* a case of Rust's analytic value
being "more accurate than Julia's FD" — it was Rust's own supposedly-exact
constant that hadn't actually converged.

**Fix**: `Capillary.jl`'s `make_linop` now computes `dγ0`/`dnwg0_re`/`dnwg0_im`
inside `setprecision(BigFloat, 1024) do ... end` (2x margin over where 512
bits already converged), rather than relying on the ambient default. This
improved *every* measured config, not just the one that exposed the bug:
the 125 μm reference config's analytic-vs-`dispersion` agreement went from
~1.86e-11 to ~9.6e-14, and its fixed-step full-solve `rel_solve` went from
~7.3e-5 to ~2.7e-7 (see `test_native_zdep_linop.jl`). The 13 μm config's
analytic-vs-ground-truth agreement went from ~3.0e-7 to ~5.8e-10, and its
full-solve `rel_grad` (see `test_gradient.jl`) from the value that motivated
the (now reverted) `< 0.15` tolerance down to ~1.3e-4 — back in line with
this document's originally-intended tier.

**Lesson**: "promote to BigFloat and reuse the same adaptive-FD algorithm"
only gets the claimed precision if the promoted computation actually
converges at whatever precision is ambient at the call site — it is not
automatically safe just because `BigFloat` is, in principle, arbitrary
precision. Any future use of this pattern for a new material/geometry
should sanity-check convergence (e.g. by comparing two different explicit
precisions) rather than trusting the default.
