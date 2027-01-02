# Native-port plans and design records

The four per-task plan documents that used to live beside this file, merged
2026-07-22 so the native-port doc set is one reference set plus one plans file.
Each section below preserves the original design narrative. Historical status
labels describe their checkpoint; only BACKLOG maintains live status.
Follow its [documentation ownership rules](../BACKLOG.md#documentation-ownership).

**These are decision records, not a queue.** Several record a deliberate
*no* or a parked scope — read them before proposing that work again.
Live status for every item is in [`../BACKLOG.md`](../BACKLOG.md); this file is
the durable rationale.

| Section | Item |
| --- | --- |
| [FFTW wisdom persistence](#1-fftw-wisdom-persistence-in-the-native-path-backlog-s1-item-1) | S1 item 1 |
| [SoA conversion](#2-full-soa-conversion-of-the-resident-field-backlog-s1-item-6) | S1 item 6 |
| [Threading the native RHS](#3-threading-the-native-rhs-backlog-s2) | S2 |
| [Standalone CLI](#4-standalone-cli-luna-cli-backlog-s6-item-3) | S6 item 3 |
| [Multi-mode StepIndex](#5-native-multi-mode-stepindexmode-backlog-phase-i-item-5) | Phase I.5b |
| [Beyond-Luna math](#6-beyond-luna-math-options-backlog-phase-j-item-6) | Phase J.6 |
| [2026-07-31 correctness, safety, CI, and GPU campaign](#11-2026-07-31-correctness-safety-ci-and-gpu-campaign) | Correctness, safety, CI, and first ADK slice |
| [GPU mode-averaged SDO Raman](#12-gpu-mode-averaged-sdo-raman) | S3 broader GPU physics |
| [Portable installation on ARM64 and CPU-only hosts](#13-portable-installation-on-arm64-and-cpu-only-hosts) | S6 item 4 |
| [Public claims and backend comparison benchmark](#14-public-claims-and-backend-comparison-benchmark) | Public release audit |
| [Julia-free Python distribution](#20-julia-free-python-distribution) | Python roadmap |
| [Repository hygiene](#27-repository-hygiene-review-2026-09-20) | Static maintenance audit |

---


## 1. FFTW wisdom persistence in the native path (BACKLOG S1 item 1)

Status: **Implemented.** Written 2026-07-09 as a plan; the fix has since
landed — native-path wisdom persistence is opt-in via
`AMALTHEA_NATIVE_FFTW_WISDOM`, **default OFF** (`src/Config.jl:96`,
`src/RK45.jl:50`, `test/test_native_fftw_wisdom.jl`). The analysis below is
retained because it is the only written record of *why* persistence is
opt-in rather than on: the two risks it identifies (per-construction export
cost, and wisdom-dependent plan selection making runs non-reproducible
across machines) are the reasons for the default.

Related tracking: `BACKLOG.md` → S1 item 1 (now in
[`../ARCHIVE.md`](../ARCHIVE.md)). Cross-reference:
[`VANILLA_LUNA_ISSUES.md`](VANILLA_LUNA_ISSUES.md). Do not treat this plan or
that doc as more authoritative than the primary sources (the code +
`BACKLOG.md`).

---

### 1. Context (why this matters — read first)

The native-Rust resident stepper (`RustNativeStepper` in `src/RK45.jl`, backed by
`NativeSim`/`CpuNativeSim` in `amalthea/src/native.rs`) owns its own resident
FFTW plans for the lifetime of a `solve()`. Earlier today (commit `1d8ab82`,
re-verified `f88ea43`) we added **FFTW planner-wisdom persistence** to this path,
mirroring how vanilla Julia Luna's `Utils.loadFFTwisdom`/`saveFFTwisdom` wrap
every `prop_capillary`/`prop_gnlse` setup. The mechanism:

- `amalthea/src/fftw.rs`: `FftwApi` binds `fftw_import_wisdom_from_filename` /
  `fftw_export_wisdom_to_filename` (dlsym, both best-effort — any failure returns
  `false`, never panics).
- `amalthea/src/native.rs`: `set_fftw_plans` takes a trailing `wisdom_path` and
  **imports wisdom right after `FftwApi::load`, before any plan is created**; a
  new `wisdom_export` trait method + `native_export_fftw_wisdom` FFI lets Julia
  trigger an export.
- `src/RK45.jl`: the `RustNativeStepper` constructor **always** computes a wisdom
  path (`joinpath(Utils.cachedir(), "native_fftw_wisdom_$(threads)threads")` — a
  *new, dedicated* file, deliberately not shared with `Utils`' own
  `FFTWcache_*threads`/`mkpidlock` file) and — critically — **exports wisdom once
  at the end of every single construction**, not once per process.

Two problems were flagged (both in the `BACKLOG.md` S1 item-1 entry):

**Problem 1 — performance (flagged, never benchmarked).** Exporting on *every*
construction means every `RustNativeStepper()` pays disk I/O + FFTW's internal
planner-lock, even for workloads that build thousands of short-lived steppers
(parameter scans). This could be a net regression versus not persisting at all.

**Problem 2 — reproducibility (found + empirically confirmed today).** Before this
change, native plans were always fresh `FFTW_ESTIMATE` plans with no wisdom
involved — deterministic by grid size alone. Now that import runs *before*
planning, plan selection can vary with accumulated wisdom (both the on-disk file
shared across all machine runs, AND FFTW's in-process wisdom pool that grows as
plans are created). Via the RK45 adaptive controller's documented near-cancellation
sensitivity (`b5-b4≈0`; TESTING.md §3), a different
plan's ~1e-15 summation-order difference can nudge the controller onto a different
`dt` sequence and change the step count. Empirically: running the `rust` Julia test
group's 43 files as **one** process gives 42098/42098 assertions; **splitting** into
many processes (concurrent *or* fully sequential — a write race was ruled out)
consistently gives 42081/42081. A stable 17-assertion swing from process topology
alone, no failures either way. Final accuracy still respects `rtol`/`atol`; only the
step-path / bit-level reproducibility is weakened.

**The single most important technical fact for choosing a fix** (verify the pointers
below yourself before acting; they were true at write time):

> **Export throttling fixes Problem 1 only. Problem 2 is driven by *import* + the
> in-process wisdom pool — never by export.** Any "fix reproducibility by exporting
> once per process" idea is wrong. Keep this distinction load-bearing.

There are therefore **two independent channels** feeding Problem 2:

1. **Disk channel** — the persisted on-disk file. This is what makes *consecutive
   runs on one machine diverge*: run 2 imports what run 1 wrote. Fully eliminable.
2. **Pool channel** — FFTW's process-global in-process wisdom pool. Native
   `dlopen`s the **same** `FFTW_jll.libfftw3` that Julia's `FFTW.jl` uses
   (`src/RK45.jl:963` passes `FFTW.FFTW_jll.libfftw3`; `amalthea/src/fftw.rs:64`
   opens it `RTLD_GLOBAL`), so there is exactly **one** shared global wisdom pool
   for the whole process. Planning always consults it regardless of the
   `FFTW_ESTIMATE` flag. **No import-side change can fully eliminate this channel**
   without `fftw_forget_wisdom()`, which is process-global and would corrupt
   Julia's own FFTW.jl plans — not viable. The real determinism boundary is
   therefore *"one fresh process per simulation."*

**Pre-existing-in-Luna caveat (verify, don't just repeat).** Vanilla Luna's default
FFTW mode is `FFTW.PATIENT` (`src/Luna.jl:13`), and `loadFFTwisdom`/`saveFFTwisdom`
wrap every setup entry point (over a dozen call sites in `src/Luna.jl`; the funcs
are `src/Utils.jl:84` and `:99`). `saveFFTwisdom` even `rm`s and rewrites the whole
file on *every* call, guarded by `mkpidlock`. So (a) "export on every setup" is not
novel — Julia already does it; and (b) PATIENT does empirical timing search, which
is *more* nondeterministic than what we added. **But note the asymmetry that makes
our case weaker, not stronger:** the native path plans with `FFTW_ESTIMATE`
(`src/RK45.jl:985` passes `64` = `1<<6`), whose whole point is to skip measurement
and pick a plan from cheap heuristics. ESTIMATE neither runs timings nor produces
meaningful new wisdom; imported wisdom only helps if a *MEASURE/PATIENT* plan for
that exact size+flags already exists in the file. Since the native path *only ever*
plans with ESTIMATE, it likely never writes wisdom worth importing — meaning **the
speedup Problem-1's feature is supposed to buy may be near-zero here.** This is the
crux of the recommendation and must be **measured, not asserted** (see §6).

---

### 2. Confirmed current state (exact locations, verified at write time)

`amalthea/src/fftw.rs`
- L152–156: `ImportWisdom` / `ExportWisdom` fn-ptr typedefs (return `c_int`,
  nonzero = success — FFTW's convention, opposite this file's usual 0=success).
- L171–172, 218–221, 235–236: `Option<…>` fields on `FftwApi`, dlsym'd in `load`
  (miss → `None` → later no-op).
- L247–255: `import_wisdom_from_filename(&self, path) -> bool` — takes
  `PLANNER_LOCK`, calls the fn, `!= 0`.
- L260–268: `export_wisdom_to_filename(&self, path) -> bool` — same shape.
- Note L16–22: the planner-flag doc — bit-parity requires matching the flag used
  by the run under test; tests use `:estimate`, package default `:patient`.

`amalthea/src/native.rs`
- L2419: `set_fftw_plans` trait sig — trailing `wisdom_path: *const c_char`.
- L2436–2445: `wisdom_export` trait method + doc ("Call once, after all
  `set_*_params` … wisdom is process-global").
- L2553–2589: `CpuNativeSim::set_fftw_plans` impl. **L2569–2573**: the import —
  `if !wisdom_path.is_null() { … import_wisdom_from_filename(wisdom_str) }`,
  before the `RealFft1d::new` / `ComplexFft1d::new` plan creation at L2579–2585.
- L2590–2599: `CpuNativeSim::wisdom_export` impl (returns 1 if `fftw_api` is
  `None` or path null/bad, else 0/1 from the export).
- L3496–3509: `native_set_fftw_plans` FFI export (threads `wisdom_path` through).
- L3511–3524: `native_export_fftw_wisdom` FFI export.
- (Not shown but stated in BACKLOG: `CudaNativeSim::wisdom_export` is a stub
  returning 1/"unavailable" — confirm before editing if touching the GPU path.)

`src/RK45.jl` (all inside the `RustNativeStepper` constructor)
- L963: `lib_path = FFTW.FFTW_jll.libfftw3`.
- L965–981: computes `native_wisdom_path` (`try joinpath(Utils.cachedir(),
  "native_fftw_wisdom_$(Utils.FFTWthreads())threads") catch "" end`).
- L983–987: `native_set_fftw_plans` ccall — passes `native_wisdom_path` and the
  literal `64` (FFTW_ESTIMATE) as `flags`.
- L1830–1837: **the per-construction export** — `if !isempty(native_wisdom_path)
  … mkpath … ccall(:native_export_fftw_wisdom …)`. This is the line that runs on
  every construction.
- Constructor spans ~L900–L1844; `step!` at L1846; `interpolate` at L1882.

Vanilla comparison
- `src/Luna.jl:13` — `settings["fftw_flag"] => FFTW.PATIENT`.
- `src/Utils.jl:84` `loadFFTwisdom` / `:99` `saveFFTwisdom` (`mkpidlock`,
  `FFTWcache_$(FFTWthreads())threads`).

Benchmark harness (already exists — Phase G.3)
- `test/benchmark_native_default.jl`. Run standalone:
  `julia --project test/benchmark_native_default.jl`. Sets `:estimate` mode.
  Check 1 (`@assert`): default `prop_capillary` selects `RustNativeStepper`
  (`RK45._LAST_STEPPER_TYPE[]`). Check 2: native's own per-step wall time on a
  **fixed-dt** run (adaptive-path confound deliberately removed), written to
  `test/benchmark_result.json` (`customSmallerIsBetter`). **This harness does not
  currently construct many steppers in a loop — it builds one. It must be extended
  (see §6) to exercise the scan/perf question; it cannot answer Problem 1 as-is.**

---

### 3. Candidate fixes (with tradeoffs)

Throughout: "import" = reading the on-disk file into the shared pool before
planning (the reproducibility-relevant action); "export" = writing the pool to
disk after planning (the perf-relevant action).

#### C1. Export once per process (guard flag), keep import every construction
- *How:* a Julia-side `const _NATIVE_WISDOM_EXPORTED = Ref(false)` (or a Rust
  `AtomicBool`); export block runs only on the first construction.
- *Pros:* trivial; kills the per-construction disk-write + planner-lock that is
  Problem 1's dominant cost. Minimal surface.
- *Cons:* **does not touch Problem 2** — import still runs every construction, the
  disk channel still diverges run-to-run, the pool channel is untouched. Also
  loses wisdom that *later, larger-grid* constructions in a long session would
  have contributed (first construction "wins" the export). For ESTIMATE-only
  planning that lost wisdom is probably worthless anyway (see §1 crux), which is
  itself an argument that the whole feature is low-value.

#### C2. Construction-count / elapsed-time threshold (export every Nth, or ≤1×/M s)
- *Pros:* bounds export cost while still refreshing wisdom occasionally.
- *Cons:* introduces an arbitrary tuning constant with no principled value;
  still doesn't address Problem 2; more code/state than C1 for no reproducibility
  gain. Rejected — complexity without solving the harder problem.

#### C3. Env-var opt-in, **default OFF** (mirror the `AMALTHEA_USE_RUST_CUDA_NATIVE`
gating pattern)
- *How:* Julia reads e.g. `AMALTHEA_NATIVE_FFTW_WISDOM` once. Default/unset ⇒ pass an
  **empty** `wisdom_path` to `native_set_fftw_plans` (Rust already treats `""` as
  "no import" — `CStr::from_ptr("").to_str()` is `Ok("")`, opening `""` fails the
  best-effort import) **and** skip the export ccall entirely.
- *Pros:* solves Problem 1 **completely** (zero import, zero export, no I/O, no
  planner-lock, no guard machinery). Solves the **disk channel** of Problem 2
  completely — restores the pre-`1d8ab82` clean per-grid-size determinism as the
  default; consecutive identical runs on one machine stop diverging. Simplest
  possible diff (one env read, gate two existing blocks). Matches the fork's
  established "native accel is on, extra risk features are opt-in" convention.
- *Cons:* users get zero wisdom benefit unless they opt in — **but only a con if
  that benefit is real, which under ESTIMATE-only planning is doubtful and must be
  measured (§6).** Does not touch the **pool channel** (single-process scans keep
  a shared pool) — but nothing short of `fftw_forget_wisdom` can, and that's not
  viable (see §1). Opt-in still available for anyone who wants persistence.

#### C4. Default ON but export-once-per-process; add a kill-switch env var
- Essentially C1 + an escape hatch. *Pros:* preserves any speedup by default while
  bounding export cost; kill-switch gives reproducibility-sensitive scans an out.
  *Cons:* more machinery (guard flag *and* env read); **default still imports
  every construction, so the default still has Problem 2's disk channel** — the
  worst reproducibility flavor stays on by default. Strictly more complex than C3
  and worse on reproducibility-by-default.

#### Where the fix should live
Prefer **Julia (`src/RK45.jl`)**: the env read + gating both blocks there means
**no Rust rebuild** is needed and the empty-path / skip-export contract already
exists on the Rust side (import treats `""` as no-op; export is simply not called).
The Rust import/export plumbing (`fftw.rs`, `native.rs`) stays as-is — it is
correct and reusable; we only change *when Julia asks for it*. Touch Rust only if
you later choose a Rust-side `AtomicBool` guard (not recommended — keep state in
Julia where the policy lives).

---

### 4. Recommended approach

**Adopt C3: make on-disk wisdom persistence opt-in, default OFF, and make the
default decision benchmark-gated.**

Justification against the tradeoffs:
- It solves Problem 1 outright (no export cost at all by default) — strictly
  better than throttling (C1/C4) and with less machinery.
- It is the safer reproducibility default: it removes the **disk channel**, which
  is the specific mechanism that makes *consecutive identical runs on one machine
  diverge*. That is the worst nonreproducibility flavor and the one we can kill
  cleanly. The **pool channel** remains (single-process multi-sim), but that is a
  fundamental consequence of sharing one global FFTW pool and is honestly bounded
  by "one process per sim," which is how scans already run (`scans.rs`' `ScanQueue`
  parallelizes across *processes*).
- The task's "opt-in defeats the point of Problem-1's feature" objection only
  bites if the ESTIMATE-path wisdom speedup is real. **Do not assert it either
  way — measure it** (§6). If the benchmark shows negligible speedup, default-OFF
  wins with the objection moot. If it shows a real gain, flip to C4 as the
  documented fallback (see §7).

#### Concrete steps

1. **`src/RK45.jl` — read the toggle once.** Near the top of the module (beside
   the other `AMALTHEA_USE_RUST_*` reads), add a small helper, e.g.
   `_native_wisdom_enabled() = get(ENV, "AMALTHEA_NATIVE_FFTW_WISDOM", "0") == "1"`
   (choose the exact name to match repo convention — grep existing `AMALTHEA_` env
   reads first; `AMALTHEA_USE_RUST_CUDA_NATIVE` uses `"1"` truthiness). Default OFF.

2. **`src/RK45.jl` — gate the import path (L965–986).** Only compute a non-empty
   `native_wisdom_path` when the toggle is on; otherwise pass `""` to the
   `native_set_fftw_plans` ccall (keeps the `Cstring` arg type-stable; Rust
   no-ops on `""`). The `flags=64` argument is unchanged. Keep the whole thing in
   the existing `try/catch → ""` guard so a `cachedir()` failure still can't throw.

3. **`src/RK45.jl` — gate the export block (L1830–1837).** Wrap in the same
   toggle. When off, the block is skipped entirely — no `mkpath`, no ccall. (The
   existing `!isempty(native_wisdom_path)` check already makes this fall out
   naturally if step 2 leaves the path empty when off, but gate explicitly for
   clarity.)

4. **No Rust changes required** for the recommended default. Leave
   `fftw.rs`/`native.rs` wisdom plumbing intact — it is exercised only when a user
   opts in. Do **not** delete it: it's the mechanism the opt-in and the C4
   fallback both rely on.

5. **Docs.** Update `BACKLOG.md` S1 item 1 (mark the open risk resolved with the
   chosen default + the benchmark number that justified it). Add one line to
   `docs/dev/native-port/ARCHITECTURE.md` §6
   (fallback/opt-in catalog) documenting `AMALTHEA_NATIVE_FFTW_WISDOM`. Note the
   determinism boundary ("one process per sim") in `VANILLA_LUNA_ISSUES.md`.

#### New tests

- **T1 (opt-out is the default, and is a true no-op).** A `@testitem tags=[:rust]`
  with the usual FFTW skip-guard: construct several `RustNativeStepper`s in one
  process with the toggle **unset**; assert the dedicated wisdom file
  (`joinpath(Utils.cachedir(), "native_fftw_wisdom_*threads")`) is **not**
  created/modified (snapshot mtime/existence before and after). This pins "default
  OFF writes nothing to disk."
- **T2 (opt-in exports at most once, and imports).** With the toggle **on**,
  construct N steppers in one process; assert the wisdom file exists after the
  first and (if C4 is ever chosen) that export ran once. For pure C3 (export every
  construction *when opted in*), instead assert the file exists and is non-empty
  and that construction 2 does not error — the once-per-process assertion only
  applies if you also add the guard. Keep T2 minimal; its job is "opt-in path
  still works," not perf.
- **T3 (reproducibility — the real verification, see §5).**

Testing note: T1/T2 must set/unset the env var *within* the test and restore it in
a `finally`, and must run in a process where `Utils.cachedir()` is writable. Guard
with the same "no FFTW → skip" pattern as `test/test_native_phase*.jl`.

---

### 5. How to verify the fix does not reintroduce the reproducibility gap

**Do not promise the 43-file single-vs-split count returns to 42098.** That number
(42098 single / 42081 split) reflects *both* channels. Turning persistence off
removes the disk channel but leaves the pool channel, so a residual single-vs-split
difference *may persist* and would be a **test-topology artifact, not a user bug.**
Frame verification around what the fix actually guarantees, and design the
experiment to *distinguish the two channels*:

1. **Disk-channel determinism (the real win — this MUST hold).** With the toggle
   **off** (the new default), run the same simulation (or the 43-file `rust` group)
   **twice in a row on the same machine, same process topology**, starting from a
   *pre-deleted* cache dir the first time. The two runs must produce **identical**
   assertion counts / step paths. Before the fix, run 2 could differ from run 1
   because run 1 wrote wisdom that run 2 imported. After the fix, no file is
   written, so run-to-run on fixed topology is deterministic. This is the headline
   guarantee and the acceptance criterion.

2. **Isolate the residual (pool) channel.** Re-run the 43-file group **single
   process vs split**, toggle **off**, cache dir deleted first. Two outcomes, both
   acceptable and both informative:
   - Counts now **match** ⇒ the disk channel was the sole driver; determinism is
     fully restored for practical purposes. Best case.
   - Counts **still differ** ⇒ the residual is the shared in-process pool
     (a single-process test artifact). Confirm by a **third** control: run the 43
     files split into **one process each** (fully isolated) — that must be
     internally reproducible run-to-run and is the configuration real scans use.
     Document the single-process residual as an inherent consequence of the shared
     global FFTW pool (§1 pool channel), not a regression.

3. **Confirm the disk channel really is off.** After a full default-toggle run,
   assert the `native_fftw_wisdom_*threads` file does not exist / was not touched
   (this is T1 at gate scale).

Interpretation: the acceptance bar is **(1) holds** (fixed-topology run-to-run
determinism restored) and **(3) holds** (no disk writes by default). A residual in
(2) is expected and documented, not a failure.

---

### 6. Benchmark that gates the default decision

The whole "opt-in defeats the point" objection hinges on whether ESTIMATE-path
wisdom actually speeds anything up. Measure it before finalizing the default.

- **Extend `test/benchmark_native_default.jl`** (or add a sibling
  `test/benchmark_native_wisdom.jl` so the tracked CI number isn't perturbed) to
  add a **scan-shaped** case: construct N (e.g. 200–2000) `RustNativeStepper`s in a
  loop over a spread of grid sizes, timing total construction wall-clock, under
  three configs in **separate fresh processes** (cache dir cleared between):
  1. persistence **off** (proposed default);
  2. persistence **on, export every construction** (today's behavior);
  3. persistence **on, export once per process** (C1/C4 shape), if you want the
     C4 fallback number too.
- **Report:** (a) total construction time off vs on-every (Problem 1 magnitude);
  (b) whether config-2 constructions are *faster to plan* than config-1 (does
  imported wisdom help ESTIMATE at all?); (c) per-construction export cost
  (config-2 minus config-3).
- **Decision rule:** if config-2 planning is not measurably faster than config-1
  (expected, given ESTIMATE), **default OFF (C3) is justified with no downside.**
  If config-2 *is* meaningfully faster, reconsider C4 (default on, export-once) and
  record the numbers in `BACKLOG.md`.

Run standalone, uncontended: `julia --project test/benchmark_native_default.jl`
(never inside the shared test matrix — wall-clock needs a dedicated runner).

---

### 7. User-facing behavior changes

- **New default (persistence OFF):** out-of-the-box native runs no longer read or
  write the `native_fftw_wisdom_*threads` cache file. Effect on a **one-shot**
  simulation: none measurable (ESTIMATE plans were already the behavior; the cache
  bought little). Effect on **scans / long REPL sessions:** they lose whatever
  cross-run wisdom accumulation they currently get — but per §1/§6 that benefit is
  probably ~0 under ESTIMATE, and in exchange they gain **run-to-run
  reproducibility** and drop the per-construction disk-write. Net: acceptable, and
  arguably strictly better for a scientific tool where reproducible scans matter.
- **New opt-in (`AMALTHEA_NATIVE_FFTW_WISDOM=1`):** restores today's persistence for
  anyone who measures a benefit on their hardware/config. Documented as
  "speed-over-strict-reproducibility." If C4 is adopted instead of C3 as default,
  the flag becomes a **kill-switch** (`=0`) with the opposite polarity — pick the
  polarity to match whichever default the §6 benchmark selects, and state it
  explicitly in `ARCHITECTURE.md` §6.
- **Determinism boundary to communicate:** even with persistence on, exact
  step-path reproducibility is only guaranteed **one fresh process per simulation**
  (shared global FFTW pool). Scans that need bit-identical step paths should run
  one sim per process (which `ScanQueue` already does) and/or keep persistence off.
- **Open verify-later note (do not resolve now):** native always sets
  `FFTW_UNALIGNED` in its plan flags (`fftw.rs`, `ComplexFft1d::new`/
  `RealFft1d::new`). FFTW wisdom is keyed on exact flags, so it is **uncertain
  whether native's plans ever actually match/reuse Julia's FFTW.jl wisdom** (Julia
  doesn't force `FFTW_UNALIGNED`). This further weakens the "shared speedup"
  argument for persistence but is not needed to decide this fix — flag it for a
  future session, don't chase it here.

---

### 8. Execution checklist (for the future session)

1. `grep` existing `AMALTHEA_` env reads in `src/RK45.jl` to match naming/truthiness
   convention; pick the flag name.
2. Edit `src/RK45.jl`: add the toggle helper; gate the import path (L~965–986) to
   pass `""` when off; gate the export block (L~1830–1837) to skip when off.
3. Add tests T1/T2 (`test/test_native_fftw_wisdom.jl` or fold into an existing
   `test_native_phase*.jl`), env-var set/restore in `finally`, FFTW skip-guard.
4. Extend the benchmark (§6); run it standalone; record numbers.
5. Run verification §5 steps 1 & 3 (must pass); run step 2 and document the
   residual.
6. Update `BACKLOG.md` S1 item 1 (resolve the open risk),
   `docs/dev/native-port/ARCHITECTURE.md` §6, `VANILLA_LUNA_ISSUES.md`.
7. Full 7-group gate as the final correctness check (expect `rust` green; the exact
   count may legitimately shift from 42098 now that default import is off — that is
   the *point*, not a regression; confirm no *failures*).
8. Commit (no `Co-Authored-By` trailer — user preference).


---


## 2. Full SoA conversion of the resident field (BACKLOG S1 item 6)

Status: **Parked 2026-07-10 (negative ROI). Phase 0 stays committed as
infrastructure; Phases 1-4 will not be built.** Explicitly flagged for
reconsideration once the rest of the current BACKLOG.md work is finished
— see "Ceiling measurement" below for why, and revisit if a future
workload profile changes the picture. See BACKLOG.md's S1 item 6 entry
for the live status line; this file is the durable writeup (survives a
context reset), not the status tracker.

### Ceiling measurement (2026-07-10) — read this before resuming Phase 1

Before writing the Phase 1 rewrite, measured `apply_prop_cached`'s actual
share of `step()`'s own wall time, using temporary `Instant`-based counters
(added to `native.rs`, read via a temporary FFI accessor, then fully
reverted — `git diff` was empty afterward). Workload: the same
mode-averaged + plasma + kerr fixed-dt configuration
`benchmark_native_default.jl` uses, 2000 steps.

```
wall clock for 2000 steps: 4.206 s
sum of step() internal timers: 4.187 s
sum of apply_prop_cached time: 0.082 s
apply_prop share of step() internal time: 1.95%
apply_prop share of wall-clock time: 1.94%
```

`apply_prop_cached` — the ~14 calls/step this whole effort targets — is
**~2% of step() time**. Even a perfect 2.6× speedup on it (the isolated
Criterion spike's best case, Phase 0's benchmark) caps the *entire* SoA
conversion's end-to-end win at roughly **1.2%** for this workload: the
O(n) exp-linop multiply sits next to O(n·log n) FFTs called several times
per stage across all 7 RK stages, and those FFTs dominate `step()`'s time.
Phase 2's split-DFT FFTW plans wouldn't recover the gap either — FFTW's
split-array plans are typically equal-or-slightly-slower than its
interleaved plans, not faster.

This is materially different information from what motivated "proceed with
full SoA conversion" — that decision was made knowing only the isolated
microbenchmark's 2-2.6× number, not this end-to-end ceiling. Flagged back
to the user before committing to the multi-week Phase 1-4 rewrite of a
numerics-critical stepper for a ~1% ceiling. **Do not resume Phase 1
without a fresh decision from the user in light of this number.**

**Cross-workload confirmation (2026-07-10), at the user's request before
any final call:** re-ran the same measurement on two more workloads.
Radial geometry (QDHT, N=32 r-points, 500 steps): apply_prop ~2.5% of
step() time. A 16×-larger mode-avg+plasma grid (trange=4ps, n_spec=16385
vs. the default benchmark's ~1025, 500 steps): apply_prop ~1.9%. The
ceiling does not grow with grid size (an O(n) op next to O(n log n) FFTs
should, if anything, shrink its share as n grows — consistent with what
was measured) and doesn't change materially across geometry. This is not
an artifact of the one default-benchmark workload — the ~2% figure is
representative.

### Context

BACKLOG.md S1 item 6 asked for a timeboxed Criterion spike comparing AoS
(interleaved `Complex<f64>`, today's layout throughout `native.rs`) against
SoA (separate re/im `Vec<f64>`) for the exp-linop hot loop, with the rule:
only do the invasive `fftw_plan_guru_split_dft` rewrite if the spike shows
>1.3x. The spike (`amalthea/benches/exp_linop_layout_bench.rs`, committed
2026-07-10) found `apply_prop_cached`'s `y[i] *= factors[i]` multiply is
~2.0-2.6x faster under SoA across 2k/8k/16k grids — clearing the bar.

A follow-up survey (Explore agent, 2026-07-10) found the real scope is much
larger than the backlog item implies: there is no chokepoint — the
resident field and RK stage buffers are ~30 distinct `Vec<Complex<f64>>`
fields, touched directly (raw indexing, `Complex` operator overloads)
across 8 near-duplicate `rhs_*` functions (one per geometry × grid-type
combination: mode-avg/radial/modal/free-space × RealGrid/EnvGrid). `fftw.rs`
had zero split-array plan support (fixed in Phase 0 below). Every
FFT-touching kernel pays an interleave/deinterleave tax under SoA unless
split-DFT plans exist. The Julia↔Rust FFI boundary (`native_step`'s `yn`
pointer, `set_field`/`get_field`) also hard-assumes AoS interleaved layout
— Julia's own `ComplexF64` arrays are always interleaved, so that boundary
needs an AoS↔SoA shim regardless of how far the internal conversion goes.

The user was shown this expanded scope (no chokepoint, FFT round-trips pay
an interleave tax under SoA unless split-DFT plans exist, only
`apply_prop_cached` — not `weaknorm_c64`, not any `rhs_*` kernel — showed a
measured win) and explicitly chose to proceed with the full end-to-end
conversion anyway, rather than the narrower localized fix. This plan
executes that choice as a phased effort (mirroring how the native port
itself — Phases 0-8, D-I — was staged and gated), because a single
undifferentiated diff across ~30 fields and 8 RHS functions in a
numerics-critical stepper would be unreviewable and unsafe to land at once.

**Intended outcome:** the resident field, RK stage buffers, and per-geometry
scratch are stored as SoA (re/im pairs) end-to-end; FFTW calls use the new
split-DFT plan bindings instead of AoS re-interleaving; the FFI boundary
still presents Julia with interleaved `ComplexF64` (unchanged Julia-side
contract) via a thin shim at the native_step/get_field/set_field crossing;
numerical output is bit-identical to today's AoS path (same arithmetic,
same operation order, pure layout change) for every existing native-port
test (`test_native_phase{1..8}.jl` and friends) and the full 7-group gate.

### Phased implementation

Each phase lands as its own commit, gated by the **full** test suite (Rust
`cargo test` + the full 7-group Julia gate via
`test/parallel_rust_tests.py` for `rust` and the 6-group run for the rest —
per standing project practice, never a phase-specific subset), before
starting the next phase.

#### Phase 0 — `fftw.rs`: split-array plan bindings — DONE 2026-07-10
Added `fftw_plan_guru_split_dft`, `fftw_plan_guru_split_dft_r2c`,
`fftw_plan_guru_split_dft_c2r` (rank-1 only) to `FftwApi`'s bound-symbol
table (same `Library::sym` dlopen infra already used for the 8 existing
plan functions). Added 2 new wrapper types — `SplitComplexFft1d`,
`SplitRealFft1d` — each with `forward`/`inverse` taking separate
`&mut [f64]` re/im slices instead of one `&mut [Complex<f64>]`. Existing
AoS wrapper types untouched (both APIs coexist).

**Non-obvious gotcha found and fixed:** `fftw_plan_guru_split_dft` has no
explicit sign/direction argument. Per FFTW's own documentation, the
backward (unnormalized inverse) transform is obtained from the *same*
primitive by swapping the real/imaginary pointers on **both** input and
output (equivalent to conjugating twice) — not just the output, which was
the first (wrong) attempt and produced a completely different result
(caught by the bit-exact unit test against the AoS plan, `left:
15.999999999999998, right: 0.0` at index 0 — an unmistakable failure, not a
rounding discrepancy). Fixed by swapping both input and output re/im
pointers at both plan-creation time and execution time for the `inverse`
path.

3-D split variants (`SplitRealFft3d`, `SplitComplexFft3d`) deliberately
**not yet added** — no caller needs them until the free-space geometry step
of Phase 2. Add then, not speculatively now.

Verified: 2 new unit tests, `split_c2c_matches_aos_c2c` and
`split_r2c_matches_aos_r2c`, assert bit-exact (not tolerance-based)
agreement against the existing AoS plans on the same input, since both are
the same underlying FFTW plan class/algorithm — just a different buffer
layout. Full Rust suite 50/50 (48 prior + 2 new). Full 7-group Julia gate
unchanged (not yet wired into `native.rs`, so this is a no-op check): rust
42087/42087, physics 1645/1657 (12 pre-existing `@test_broken`), 
sim-interface 301/301, sim-multimode 33/33, sim-propagation 18/18,
io 2302/2302, fields 334/334.

#### Phase 1 — universal RK buffers + `ExpCache` — NOT PLANNED (negative ROI)

The instructions below are retained as the abandoned design, not a resume
point. The end-to-end ceiling measurement above overruled the isolated
microbenchmark.
Convert the 5 universal buffers touched by every geometry —
`field`, `linop`, `ks: [Vec<Complex<f64>>; 7]`, `yerr`, `ystage` — plus
`ExpCache`'s cached arrays, to SoA (`re: Vec<f64>, im: Vec<f64>` pairs, or a
small `SoaComplexBuf { re: Vec<f64>, im: Vec<f64> }` newtype with
`len()`/indexing helpers to avoid repeating `.re`/`.im` field access
everywhere). Rewrite `apply_prop_cached` and `ExpCache::get` to operate
directly on the SoA layout (no AoS↔SoA conversion at this boundary — this
is the whole point). The `step()` RK combine loops (native.rs ~3134-3143,
3206-3231) are already hand-split into `.re`/`.im` f64 arithmetic per the
survey — these become pure storage-layout changes, not arithmetic
rewrites. Every `rhs_*` function that reads/writes `field`/`ks[i]` still
needs an AoS view at its FFT boundary (Phase 2 handles this per-geometry) —
for this phase, add a temporary AoS↔SoA conversion helper at the
`rhs_*`/`step()` boundary so Phase 1 lands and is bit-identical-verified in
isolation before touching the RHS functions themselves.

**Verify:** `cargo test` (currently 50 tests), full 7-group gate, and
re-run `exp_linop_layout_bench.rs` in-repo (not synthetic) to confirm the
~2x win survives inside the real stepper, not just the isolated
microbenchmark.

#### Phase 2 — one geometry at a time: mode-avg → radial → modal → free-space
For each geometry (in this order, cheapest/most-used first), convert its
per-geometry scratch buffers (e.g. mode-avg: `eoo`, `poo`, `pre`,
`et_noise_cplx`, `eto_cplx`, `pto_cplx`, `eoo_cplx`, `poo_cplx`) to SoA and
rewrite the corresponding `rhs_*` function(s) to use the new split-DFT
plans from Phase 0 for their FFT round-trips, removing the temporary
AoS↔SoA shim introduced in Phase 1 for that geometry's buffers. Land as one
commit per geometry (4 commits total: mode-avg, radial — including
`diffraction.rs::Qdht::transform`, which also needs a split-complex path
since it's BLAS `zgemv` on an AoS buffer today — modal, free-space, adding
the 3-D split plan variants to `fftw.rs` at that point), each gated by the
full test suite before starting the next. Raman (`apply_raman_*`) is mostly
real-arithmetic already (the ADE solver operates on real `intensity`/`f64`
scratch) — only its complex accumulation boundary into the parent
geometry's `pto_cplx`-family buffer needs touching, folded into whichever
geometry phase owns that buffer.

#### Phase 3 — FFI boundary shim
`native_step`'s `yn` output pointer and `set_field`/`get_field` must keep
presenting interleaved `ComplexF64` to Julia (Julia's own array layout is
always interleaved — this is not something to change). Add a thin
interleave/deinterleave conversion exactly at this crossing (once per
`native_step` call, not per internal operation) so the Rust-internal SoA
representation is invisible to the FFI contract. Verify: `test_rust_ffi.jl`
and the full native-port test files still pass with no Julia-side changes
needed.

#### Phase 4 — cleanup + close out
Remove the temporary Phase-1 AoS↔SoA shim once every geometry has migrated
(Phase 2 complete), delete now-dead AoS wrapper types in `fftw.rs` if no
call site still uses them (keep if any geometry legitimately still needs
AoS — e.g. if a kernel turns out not to benefit and is deliberately left
AoS, document why in a comment rather than silently converting it for
uniformity). Update BACKLOG.md's S1.6 entry from "phased, in progress" to
resolved, with the final measured end-to-end speedup on
`benchmark_native_default.jl` (not just the isolated microbenchmark) as the
closing number. Update `ARCHITECTURE.md` if the field storage description
there references AoS layout.

### Verification (every phase)

- `RUSTFLAGS="-D warnings" cargo test --release` — must stay 100% green,
  zero warnings.
- Full 7-group Julia gate: `rust` group via
  `python3 test/parallel_rust_tests.py` (max 10 workers, current baseline
  42087/42087) plus the other 6 groups
  (physics/sim-interface/sim-multimode/sim-propagation/io/fields) via
  `LUNA_TEST_GROUP=<group> julia --project test/runtests.jl` — full suite,
  not a phase-specific subset, per standing project practice.
- No Julia-side test changes should be needed at any phase — the FFI
  contract (Phase 3) is designed to keep the external interface identical;
  if any existing `test_native_phase*.jl` needs modification to pass, that
  is a signal something in the phase broke the intended invisibility of
  the internal layout change, not an expected/acceptable diff.

### Gotcha: sandbox filesystem restrictions during test runs

Not related to the SoA work itself, but bit this session (2026-07-10):
running the Julia test gate under the default sandboxed Bash tool fails
every single test with `SystemError: opening file
"/home/diego/.julia/logs/scratch_usage.toml": Read-only file system` —
Julia's `Scratch.jl` tries to write a usage-tracking file outside the
sandbox's writable paths on every `Scratch.get_scratch!` call (used by
`Utils.cachedir()`). This produces failures that look like a real
regression (all workers `rc=1`, garbled pass/total counts) but are purely
a sandbox artifact. Fix: run the test commands with the sandbox disabled.


---


## 3. Threading the native RHS (BACKLOG S2)

Status: **Complete 2026-07-22.** Radial plumbing/FFT/plasma/Raman,
modal cubature-node evaluation, and free-space 3-D FFT planning all landed.
Phase 3 was originally
implemented, committed, pushed, then REVERTED (2026-07-10) after a
post-push wall-clock benchmark surfaced an intermittent segfault. The
revert's isolation experiment correctly implicated
`apply_plasma_radial`'s parallel branch but misdiagnosed the mechanism as
a Rust-side out-of-bounds write. **Actual root cause (found 2026-07-11 via
ASAN + Valgrind + a direct crash repro with `coredumpctl`/gdb): a missing
GC root, not a memory-safety bug in the parallel code.**
`native_set_plasma_params` stores a raw pointer into a Julia-owned,
Rust-allocated `PptIonizationRate`/`AdkIonizationRate`, re-dereferenced on
every future `native_step` call — but `RustNativeStepper` never kept a
Julia-level reference to the owning handle after construction, so Julia's
GC (which runs concurrently with a blocking `ccall`, invisible to native
Rust threads) could finalize/free it mid-solve. Threading only widened
the race window; the same latent bug existed on the sequential path too.
Fixed via a new `_gc_roots::Vector{Any}` field on `RustNativeStepper`
(`RK45.jl`) that roots every such handle for the stepper's lifetime — see
BACKLOG.md's S2 entry for the full postmortem, repro method, and
verification (8-cycle stress repro with forced `GC.gc()` between cycles,
full 7-group gate). This file is the durable plan (survives a context
reset), not the status tracker — see BACKLOG.md's S2 entry for the live
status line.

### Context

S1.6 (the SoA/split-complex conversion) was measured and parked: the
exp-linop multiply it targeted is only ~2% of `step()` time, so its
ceiling was too small to justify the rewrite. That investigation also
confirmed FFT/RHS work dominates `step()` time — which is exactly what S2
targeted. The paragraphs below preserve the pre-implementation design.

An Explore survey (2026-07-10) found the risk profile is better than the
backlog's own framing suggested. The backlog warns "one scratch slab per
rayon worker (never shared) — this is precisely the bug the Julia
`Threads.@threads` `pointcalc!` race had." In `rhs_radial`
(`amalthea/src/native.rs:1343+`), the two candidate FFT loops (Step 1
`fft.inverse` per r-column, Step 6 `fft.forward` per r-column) already
operate on **disjoint column slices of column-major, matrix-shaped
buffers** (`radial_eoo`/`radial_eto`/`radial_pto`/`radial_poo`, each sized
`n_time_over*n_r` or `n_spec_over*n_r`) — not a single shared per-call
scratch reused sequentially. FFTW's own documented contract (`fftw.rs:32-34`)
is that `fftw_execute*` (unlike `fftw_plan_*`) is thread-safe when called
concurrently against one shared plan with distinct buffer arguments. Same
finding for `apply_plasma_radial` (native.rs:982-1032): `plas_rate`/
`plas_fraction`/`plas_phase`/`plas_j`/`plas_p` are already `n_time_over*n_r`
matrices indexed by the same `start..end` column slices — also
safe-by-construction. The one genuine shared-mutable-state hazard is
`apply_raman_radial`'s single resident `raman_solver` and (when
`raman_thg == false`) the shared Hilbert-transform scratch — both reused
sequentially across r-columns today, which *would* race under naive
parallelization. QDHT itself is a single batched dense operation across
all columns, not a per-column loop — it already has its own internal
rayon fallback path when no BLAS is found.

**Scope for this pass:** radial geometry only (BACKLOG.md S2 items 1-2).
Modal (item 3) and free-space (item 4) are structurally independent and
left as separate, not-started follow-ups. Item 5 (error-norm reduction
stays sequential) needed no code change — confirmed already sequential.

### Phase 1 — plumbing: `native_set_threads` + per-sim thread pool — DONE 2026-07-10

Added `n_threads: usize` (default 1) and `thread_pool: Option<rayon::ThreadPool>`
to `CpuNativeSim`, a `set_threads` `NativeBackend` trait method (no-op
stub for `CudaNativeSim`), and a `native_set_threads` FFI entry point,
wired from Julia's `Threads.nthreads()` at `RustNativeStepper`
construction (`src/RK45.jl`, right after `native_set_fftw_plans`).
Deliberately builds a **per-sim** `rayon::ThreadPool` (not
`rayon::ThreadPoolBuilder::build_global()`) — the global pool can only be
configured once per process and would conflict with `QdhtFfiHandle`'s
existing rayon fallback usage (currently ungated) and with multiple
sims/tests coexisting in one Julia process. Purely additive — `n_threads`
is stored but not yet read by any RHS code. Verified behavior-neutral:
full 7-group gate matches all baselines exactly.

### Phase 2 — measurement (temporary instrumentation, reverted after reading) — DONE 2026-07-10

Added temporary `Instant`-based profiling to `rhs_radial` (same pattern as
the S1.6 ceiling measurement: add, measure, revert, never commit), timing:
(a) the two FFT-per-column loops, (b) `qdht.apply_real` calls, (c)
`apply_plasma_radial`, (d) everything else (Kerr, window, noise). Measured
on `N=32` and `N=128` r-points, with and without plasma (500/200 fixed-dt
steps respectively):

| N | plasma | FFT | QDHT | plasma | other |
|---|---|---|---|---|---|
| 32 | off | 35.9% | 46.7% | — | 17.4% |
| 32 | on | 20.9% | 28.3% | 40.5% | 10.2% |
| 128 | off | 18.6% | 72.6% | — | 8.8% |
| 128 | on | 14.1% | 54.8% | 24.5% | 6.6% |

**Decision: proceed to Phase 3.** Unlike S1.6's ~2% ceiling, FFT+plasma
combined is 38-61% of `rhs_radial` time for plasma-enabled configs —
comfortably clears the bar for the parallelization work below. QDHT
dominates the rest but is already internally parallel/BLAS-backed (S1
item 5) — out of scope for this item. Instrumentation was fully reverted
(`git diff` empty on `native.rs`) before Phase 3 started.

### Phase 3 — thread the safe seams: FFT-per-column + plasma-per-column — DONE 2026-07-11

Gated behind `self.n_threads > 1` (via
`self.thread_pool.as_ref().unwrap().install(|| { ... })`, building the
pool lazily on first use):
- Step 1 (`fft.inverse` per r-column) and Step 6 (`fft.forward` per
  r-column) in `rhs_radial`: replace the sequential loop with
  `par_chunks_mut`/zipped `par_iter` over the disjoint column slices.
  Same for `rhs_radial_env` (EnvGrid, `ComplexFft1d`/complex chunks).
- `apply_plasma_radial`'s r-loop: same `par_chunks_mut` treatment — a
  direct swap of the loop construct, not a data-layout change (buffers
  are already matrix-shaped).
- **Raman stays sequential in this phase** (`apply_raman_radial` keeps
  its single shared `raman_solver` — parallelizing it safely needs one
  `TimeDomainRamanSolver` instance per rayon worker, a separate follow-up,
  not bundled here).
- QDHT, Kerr, windowing, noise injection: left as-is (QDHT already has
  its own internal parallelism; the others are cheap flat elementwise ops
  — the "other" column above is 6.6-17.4%, not worth the same treatment
  unless a future measurement says otherwise).

**Verify — bit-identical, not tolerance-based:** every parallelized loop
writes to disjoint memory with no cross-column reduction, so
`n_threads=1` vs. `n_threads=4` must produce **exactly** the same output.
Add this as an explicit assertion in `test_native_radial.jl` and
`test_native_radial_plasma.jl`: run the same solve at both thread counts,
assert exact equality (not `norm(...) < tol`). Any mismatch is a real bug
(an assumed-disjoint slice aliased, or a chunk-size miscalculation at a
specific `n_r % n_threads`), never a tolerance to loosen. Full 7-group
gate at `n_threads=1` (must match all baselines exactly) plus a second
`rust`-group-only run with 4 threads.

### Phase 4 — Raman per-worker solver, modal, free-space

- **Raman per-worker `TimeDomainRamanSolver` — DONE 2026-07-20** (radial,
  item 1 of the BACKLOG S2 entry). Each rayon task owns its **own cloned**
  solver + Hilbert scratch over a contiguous r-column group (no
  `current_thread_index`, no interior mutability). `solve()` resets state at
  entry, so a clone is bit-identical to the shared one.
- **Modal (`rhs_modal` batch callbacks) — DONE 2026-07-20.** The two
  cubature `integrand_v` callbacks (`modal_integrand_v` /
  `modal_integrand_v_full`) now hand off to `CpuNativeSim::modal_eval_pairs`,
  which parallelizes the batch's nodes across rayon workers when
  `n_threads > 1`. The core refactor: `rhs_modal_pointcalc` (a `&mut self`
  method scribbling on ~13 shared `self.modal_*`/`raman_*` scratch buffers)
  became a free-standing associated fn `modal_pointcalc(ro: &ModalRO,
  sc: &mut ModalScratch, r, θ, out)` — read-only sim state in a `Sync`
  `ModalRO` view (`&`/`Copy`/`Option<&Plan>`, FFT wrappers already `Sync`),
  every written buffer in a per-worker `ModalScratch` (pooled on
  `self.modal_scratch_pool`, entry 0 = sequential path). Nodes are split into
  `≤ n_threads` contiguous groups (`par_chunks` over coords + `fvals` zipped
  with `par_iter_mut` over the pool), each group's `out[p*fdim..]` disjoint,
  no cross-node reduction ⇒ **bit-identical** `n_threads`=1-vs-4. Measured
  parallelizable fraction (temp `Instant` counters, reverted): 90.3%
  (full=false 1 mode), 95.6% (full=true), 82.8% (2-mode) — well above the
  proceed bar (radial was 38-61%, S1.6 parked at 2%). Raman-modal threaded
  too: each worker's `ModalScratch` carries its own cloned solver + Hilbert
  scratch (same discipline as radial), Hilbert FFT plan shared read-only. No
  new GC-root hazard (the solver is Rust-owned/cloned, not a persistent raw
  pointer into Julia memory — contrast the plasma-pointer UAF fixed on
  `main`). Test: `test/test_native_modal_threading.jl` (Kerr full=false/
  full=true/2-mode/npol=2, Raman :N2, + a forced-`GC.gc()` stress loop).
- **Free-space 3-D FFT threading — DONE 2026-07-22.**
  `with_nthreads_plan` configures FFTW under `PLANNER_LOCK` and restores the
  process-global planner thread count afterward. Free-space performs one
  joint 3-D transform per stage from one caller, so `RealFft3d`/
  `ComplexFft3d` do not need `Sync`. Measured 2.46–2.51× for the transform
  and 1.43–1.51× end to end; `n_threads=1` vs 4 is bit-identical
  (`test/test_native_free_threading.jl`).

### Verification (every phase)

- `RUSTFLAGS="-D warnings" cargo test --release` — must stay green.
- Full 7-group Julia gate, sandbox disabled (see gotcha in
  `PLANS.md` §2): `rust` via
  `python3 test/parallel_rust_tests.py` (baseline 42087/42087), other 6
  via `LUNA_TEST_GROUP=<group> julia --project test/runtests.jl`.
- Phase 3's bit-identical n_threads=1-vs-4 assertion is the key new
  correctness gate — treat any mismatch as a bug, not noise.


---


## 4. Standalone CLI, `luna-cli` (BACKLOG S6 item 3)

Status: **Measured, then parked — recommend against building the item as
currently specified. A much smaller alternative ("dump-and-replay") is
sketched below as the only version of this idea that looks worth building
today.** This is a feasibility/design pass, not an implementation — no
Rust source was written, no crate dependencies were added, no existing
code was changed. Research was cut short by a mid-session scope change
("wrap up promptly, free the machine"); several sub-questions are marked
**OPEN** below rather than filled in from inference. Treat this doc as a
first pass to be extended, not a closed investigation.

### The item as currently written

> Standalone CLI (item 14) — `amalthea/src/bin/luna-cli.rs` (`[[bin]]` in
> the existing crate, not a new workspace member). TOML config in, scoped
> to native-eligible configs, HDF5 out; compare against a Julia run of the
> same config as the acceptance test. WASM demo only after the CLI exists.

Note: BACKLOG.md's own text still says `amalthea/src/bin/luna-cli.rs`
(the crate directory is `amalthea/` — confirmed via `amalthea/Cargo.toml`'s
`[package] name = "amalthea"`).

### Why this is not just "add a `[[bin]]`"

`docs/dev/native-port/ARCHITECTURE.md:161-195` (§6, written when the
native-port phases closed out) already answers the question this plan set
out to ask, in general terms:

> **(a) One-time setup and orchestration — stays Julia by design.** The
> high-level `Interface.jl` / `Output.jl` / `Grid.jl` / `Fields.jl` setup
> code (grid construction, mode solvers, Sellmeier/gas data, pulse
> synthesis), HDF5 output ... This runs once per simulation, costs
> milliseconds, and porting it buys nothing. The port's goal was "the
> *per-step hot loop* is 100% Rust", and that is achieved ...
>
> **(c) Arbitrary user closures — the one genuine barrier.** ... Closing
> this category fully would mean a declarative config format instead of
> Julia closures — that is SUGGESTIONS.md item 14's CLI, which sidesteps
> Julia entirely rather than porting it.

In other words: the project already looked at "should we port setup to
Rust" and answered no, because the entire point of the native port was
the *per-step* loop, and setup is a one-time, millisecond-scale cost. A
standalone CLI needs setup ported anyway — for a different reason (no
Julia present at all, not perf) — but it is the same porting work
ARCHITECTURE.md already classified as high-effort/low-value for the
per-step goal. This plan's job was to find out whether that porting work
is actually small (making the CLI cheap despite ARCHITECTURE.md's framing)
or actually large (confirming it). Evidence below points to large.

### Setup-path inventory: mode-averaged RealGrid, Kerr-only, single gas, constant pressure

Target config (the narrowest genuinely useful case, matching
`test/benchmark_native_default.jl`'s flagship workload minus plasma):
`prop_capillary(radius, flength, gas, pressure; λ0, λlims, trange, energy,
τfwhm, modes=:HE11, kerr=true, plasma=false, raman=false)`. Traced
`src/Interface.jl:385-450` (`_prop_capillary_args`) end to end. Classified
each piece the CLI would need to reproduce in Rust with no Julia present:

| Piece | Source | Classification | Evidence |
|---|---|---|---|
| Grid ω/t axes, windows | `Grid.jl` `RealGrid(...)` | **(b) small port** | `Grid.jl:38` builds axes via `FFTW.fftfreq`/`fftshift` (`Grid.jl:150,219,224`) — standard closed-form DFT-frequency arithmetic, no adaptive logic. Windows (`ωwin`/`twin`) are separately-defined closed-form tapers. |
| `MarcatiliMode` neff/β(ω) | `Modes.β` → `Capillary.jl` | **(a) already in Rust** | `amalthea/src/dispersion.rs` has `MarcatiliNeff`/`ChebyshevDispersion` (matches Julia bit-for-bit per existing kernel wiring). |
| `β1const` (linop group-velocity term) | `Modes.dispersion(mode,1,ω0)` = `Maths.derivative(...)` | **(b) small port** | `Modes.jl:188-199` — a genuine one-time scalar finite difference (not the Phase-7 analytic closed form, which is only for the two-point z-dependent case). Cheap to replicate once at setup. |
| `pre` (nonlinear prefactor) | `NonlinearRHS.jl:602-614` | **(b) small port** | Closed-form arithmetic on `grid.ω` + `PhysData.c`/`ε_0` constants. |
| `kerr_fac` (`density·ε_0·γ3`) | `RK45.jl:1244`, `PhysData.density`/`PhysData.γ3_gas` | **(c) large / hard dependency — worse than first assessed** | `γ3_gas` (`PhysData.jl:668-699`) is closed-form arithmetic, but it scales off `dens_1atm_0degC[material]` (`PhysData.jl:798`), a module-load-time constant computed via `density()`. **`PhysData.density(material,P,T)` (`PhysData.jl:784-795`) calls `CoolProp.PropsSI("DMOLAR",...)`** — a real-gas equation of state from the external C++ `CoolProp` library (`PhysData.jl:3` imports it), not the ideal-gas law. Reproducing Julia's actual number needs either dlopening CoolProp itself (same pattern as HDF5/FFTW, but a new native dependency with its own portability story) or accepting an unquantified systematic offset from an ideal-gas approximation at real operating pressures. This is a genuine hard dependency, not a "big but mechanical" table-transcription job as first assessed. |
| `sqrt_aeff` (effective-area normalization) | `Modes.Aeff(mode)` → `Capillary.jl:290-297` | **(b/c) medium port — smaller than first assessed** | `Aeff = radius²·aeff_intg`, where `aeff_intg = Aeff_Jintg(n,unm,kind)` is a 1-D `hquadrature` over `r·J_{n-1}(u_nm·r)^4` (`Capillary.jl:290-295`) and `unm` is a Bessel-zero from `FunctionZeros.besselj_zero` (`Capillary.jl:249-259`). The needed *quadrature primitive already exists*: `amalthea/src/cubature.rs` dlopens the native C `libcubature` (`pcubature_v`/`hcubature_v_2d`, lines 148-172) and is usable standalone today, with no Julia dependency, for exactly this kind of integral. What's actually missing is a Bessel-J evaluator and a Bessel-zero root-finder — both well-known, portable, closed-form-adjacent algorithms with no external-library dependency required — not a from-scratch quadrature engine. One-time/scalar (evaluated once per mode construction, not per RHS step). |
| Setup FFI hand-off | `RK45.jl:1250-1259` `ccall(:native_set_mode_avg_params,...)` → `amalthea/src/native.rs:5129` | confirms the shape of the gap | Rust's FFI entry point stores every argument (`towin`, `owin`, `sidx`, `pre` re/im, `beta`, `kerr_fac`, `nlscale`, `sqrt_aeff`) verbatim — it does **not** recompute any of them today. A standalone CLI must become the thing that computes all of the above, in Rust, with no fallback to ask Julia. Confirmed separately: `dispersion.rs`'s `MarcatiliNeff`/`ZeisbergerNeff` (already-in-Rust per the per-kernel wiring table) are **not** on this codepath at all — Julia's `beta` array here traces back through `NonlinearRHS.norm_βfun`/`Modes.dispersion`, never through a `ccall` into those Rust kernels. So "dispersion is already in Rust" (true for the older per-kernel accelerator) does not actually close this particular gap. |
| Pulse synthesis (`GaussPulse`/`SechPulse` → initial `Eω`) | `src/Fields.jl:105-195,654-664` | **(b) small port** | `PulseField` builds `Et` from a closed-form envelope (`Maths.gauss`/`sech`), transforms via `FT*Et` (RealGrid rfft — already in `fftw.rs`), and normalizes energy via `energyfuncs` (`Fields.jl:654-664`), a Simpson's-rule integral over `|Et|²`/`|Eω|²` — no root-finding, no external dependency. |
| Shot noise (`Et_noise`/`Emω_noise`) | `Interface.jl` `makenoise` | **OPEN — not independently verified this session** (no fork thread reached it before the cutoff). Needed even for a "Kerr-only" config since `shotnoise=true` is `prop_capillary`'s default; flag as a prerequisite check for whoever resumes this. |

**Reading across the table:** the grid axes, `pre`, `β1const`, and pulse
synthesis are genuinely small, closed-form ports. But two pieces are not:
**`kerr_fac` needs `PhysData.density`'s real-gas EOS, which is CoolProp —
an external C++ library, dlopenable in principle but a wholly new native
dependency with its own portability story**, and `Aeff` needs a Bessel-J
evaluator + Bessel-zero root-finder (smaller than first assessed, since
`cubature.rs` already supplies the quadrature primitive, but still new
special-function surface). This is materially more than "add a `[[bin]]`
and a TOML parser" — it is a second, smaller-but-real porting project
layered on top of the one that's already done, for code the native
port's own architecture doc already decided wasn't worth porting. Also
confirmed (fork B): `dispersion.rs`'s already-ported `MarcatiliNeff` is
not actually on the mode-averaged `beta`-array codepath at all (see table
above) — the "dispersion is already in Rust" comfort from the per-kernel
wiring table does not transfer to this use case.

**Additional module-level findings (fork B, `amalthea/src/*.rs` inventory):**
- `grid.rs` (58 lines) is a bare data struct with a plain positional
  constructor — no logic today builds `RealGrid`/`EnvGrid` from
  `(zmax,λ0,λlims,trange,δt)` in Rust; the native stepper receives
  Julia-built `towin`/`ωwin`/`sidx` as flat arrays already. Confirms the
  "small port" classification above is about *effort to add*, not
  "already partially done."
- `ionization.rs`: `PptIonizationRate` is a generic spline-LUT engine
  (`::from_samples`) — the actual PPT rate formula
  (`src/Ionisation.jl:467`, special-function-heavy) exists only in Julia.
  `AdkIonizationRate` looks more self-contained but wasn't fully traced
  back to its constant sources — flag as open if plasma is ever in scope.
- `raman.rs`: the ADE solver math is fully self-contained Rust; only the
  oscillator-parameter *derivation* (rotational energy levels etc., from
  `src/Raman.jl:217`) is Julia-only. Out of scope for the Kerr-only V1
  target anyway.
- `cubature.rs`, `io.rs`: both already general-purpose and
  Julia-independent (confirmed **(a) already-in-Rust-standalone**) —
  the real gaps are the physics that would need to *call* them (Bessel
  functions for `cubature.rs`'s integrand; `Output.jl`'s stats/meta
  schema for `io.rs`'s writer, addressed next).

**`Output.jl`'s actual `HDF5Output` schema** (fork A, `Output.jl:161-259`):
a top-level extensible `"Eω"` dataset (chunked, z as last index), a `"z"`
1-D extensible dataset, `"stats/*"`, `"meta/*"` (sourcecode, git commit,
cache hash, `meta/cache` sub-group), and a `"prop_capillary_args"`
string-dict group (`Interface.jl:462-468`). Dim ordering matches the
column-major reversal `io.rs`'s existing `scan_write_point`/
`create_dataset_nd_julia` already handles — the field+z part is
essentially already solved by existing Rust infra; only `meta`/`stats`
would need adding for a byte-for-byte-comparable file, and (per
`Stats.default`, `Stats.jl:495-532`) stats are not required for a V1
acceptance test — comparison can be done directly on `Eω`/`z`, with
Julia able to recompute any stats post-hoc from a Rust-written
field/z file if deeper comparison is later wanted.

**Not verified this session (flag for whoever resumes):**
- `src/Interface.jl`'s `makenoise` (shot noise) — no fork thread reached
  this before the cutoff.
- `AdkIonizationRate::rate`'s (`ionization.rs:410-458`) full independence
  from Julia-only constants — read the struct, didn't trace every
  constant to its `PhysData.jl`/`Ionisation.jl` origin. Only matters if
  plasma is ever brought into CLI scope.
- ~~Whether `optional = true` deps + `required-features` on a `[[bin]]`
  leaves `cargo build --release` (no `--features`) unaffected~~ —
  **resolved**: empirically verified in a scratch crate (not this repo,
  per the "no Cargo.toml changes" constraint): a `[[bin]]` with
  `required-features = ["cli"]` paired with `optional = true` deps gated
  behind `cli = ["dep:serde"]` is correctly skipped by plain `cargo
  build` (no bin built, no optional deps compiled); `--features cli`
  builds both. The mechanism works exactly as hoped — this is not a
  blocker.

### "Scoped to native-eligible configs" — what that boundary actually is

`docs/dev/native-port/NATIVE_SUPPORT_MATRIX.md` gives the current
eligibility surface: mode-averaged is the most complete geometry (Kerr,
plasma, Raman, shot noise, Kerr-only mixtures, and a narrow
two-point-gradient z-dependent case are all native-eligible for RealGrid).
If "native-eligible" is read as broadly as the matrix allows rather than
just Kerr-only, the CLI's setup-porting burden grows further: plasma needs
`PhysData.ionisation_potential` plus PPT/ADK rate construction, Raman needs
gas-specific spectroscopic constants from `PhysData.jl`. None of that was
traced this session — flagged as **OPEN**.

### TOML config and the cargo dependency question

`amalthea/Cargo.toml` today has exactly three dependencies: `libc`,
`num-complex`, `rayon` (plus `windows-sys` gated on `cfg(windows)`) — **no
`serde`, `toml`, or `clap`**. The crate is `crate-type = ["cdylib",
"rlib"]`, built by `deps/build.jl` via plain `cargo build --release` and
loaded by every Julia session at package init.

The standard Cargo mechanism for adding an opt-in binary without touching
the default library build is: mark `serde`/`toml`/`clap` `optional = true`,
define a `cli` feature that enables them, and add `required-features =
["cli"]` to the `[[bin]]` entry. Under that shape, `cargo build --release`
(what `deps/build.jl` runs) should not build `luna-cli` or pull in its
dependencies at all — only `cargo build --release --features cli` would.
**Confirmed this session** (in a scratch crate, not this repo, per the
"no Cargo.toml changes" constraint): this shape works exactly as
described — plain `cargo build` skips both the bin and the optional deps,
`--features cli` builds both. This is not a blocker; the mechanism is
sound and this repo's `Cargo.toml` starts from zero `serde`/`toml`/`clap`
deps today, so there is nothing to disentangle from an existing graph.

### HDF5 output and the acceptance test

`amalthea/src/io.rs` already dlopens `libhdf5` at runtime and (S6 item 2,
done 2026-07-19) has `scan_write_point` + `create_dataset_nd_julia` for
writing arbitrary named ND datasets matching HDF5.jl's column-major
dim-reversal. That's a real head start — the low-level "can Rust write an
HDF5 file Julia can read back" question is already answered yes. What's
open is how much of `Output.jl`'s actual `HDF5Output` schema (stats
groups, `meta`/`meta/cache`, the `chash` consistency check, compression
options) a V1 CLI needs to reproduce for "compare against a Julia run of
the same config" to mean anything more than "the field arrays are
plausible." A defensible **V1 scope-down**: skip `stats` entirely (Stats.jl
computation is itself Julia-only machinery — energy, etc. — and isn't
needed to validate the field propagation itself), write only `Eω`/`z`
under the same dataset names Julia would use, and compare those two
arrays directly rather than trying to byte-match the whole HDF5Output
file structure.

**On the acceptance test's meaningfulness:** because the CLI (as
specified) reimplements setup independently in Rust rather than consuming
Julia's already-computed arrays, "compare against a Julia run of the same
config" is **not a bit-parity test** — it inherits every divergence in the
setup path (Sellmeier table transcription errors, `β1const`'s finite
difference implemented with a possibly-different step size or scheme than
Julia's `Maths.derivative`, `Aeff`'s quadrature/root-finder using
different convergence tolerances than `HCubature.jl`). This is
structurally the same situation as Phase 7's β1
analytic-vs-Julia-FD divergence (`docs/dev/native-port/BETA1_ANALYTIC.md`):
a real, small, systematic difference that can accumulate coherently over
a propagation. Expect a tolerance tier in the ~1e-4 to ~1e-6 range at best
(not the ~1e-8/~1e-12 tiers documented in TESTING.md
for kernels that consume identical, Julia-computed inputs) —
and only after every setup-path piece above is actually built and its own
divergence from Julia is characterized individually, the same way Phase 7
did (a `kerr=false` control run to isolate one variable at a time). No
number can be honestly stated before that work exists.

### WASM (per the item: "only after the CLI exists")

Independent of whether the CLI is built, WASM would additionally block on
the fact that **FFTW and HDF5 are both `dlopen`ed native shared libraries**
(`amalthea/src/fftw.rs`'s `Library::sym` dlopen infra; `io.rs` same
pattern). Neither `wasm32-unknown-unknown` nor WASI has a general
`dlopen` of arbitrary host `.so`/`.dylib` files — there is no library to
find at runtime in a WASM sandbox. A WASM build would need either (a)
statically-linked/vendored WASM builds of FFTW and HDF5 (a real question
mark for HDF5 in particular — this needs its own research, not assumed
possible), or (b) dropping HDF5 for the WASM target and replacing FFTW
with a pure-Rust FFT crate at the native-port's FFT boundary — itself a
non-trivial, separate rewrite of a hot-path dependency the rest of the
crate is built around. Either path is its own multi-session project,
independent of and larger than the CLI item itself.

### Alternative shapes considered

1. **The item as specified** (TOML → pure-Rust setup → HDF5 out, no Julia
   anywhere). Evidence above: large port (Bessel root-finder + quadrature
   for `Aeff`, full gas-table transcription, plus two open items — pulse
   synthesis and noise — that could add more). **Not recommended now.**

2. **Thin CLI that shells out to / embeds Julia.** Doesn't eliminate the
   Julia dependency at all — still needs a full Julia install +
   `Amalthea.jl` loaded, just wrapped in a different entry point. Defeats
   the stated purpose (a Julia-free artifact) and doesn't unblock WASM
   either, since embedding a Julia runtime in WASM is its own much larger
   problem than the FFTW/HDF5 one above. **Not useful as a way to satisfy
   this item's goal.**

3. **Dump-and-replay: Julia exports a one-time setup dump, a genuinely
   standalone Rust CLI replays it.** Julia runs `prop_capillary_args`
   once (as it does today) and, instead of constructing a
   `RustNativeStepper` in-process, serializes every argument the existing
   `native_set_mode_avg_params`/`native_set_plasma_params`/etc. FFI calls
   already pass (the exact arrays in the inventory table above — this
   reuses S6 item 2's `create_dataset_nd_julia` writer, or a simpler flat
   binary format) to a file. `luna-cli` (still behind an opt-in `cli`
   feature) loads that file and drives `native_step` to completion using
   the *existing, unmodified* `native.rs`, writing `Eω`/`z` out via
   `io.rs`. **This is dramatically smaller** — zero new setup-porting work
   (no Sellmeier tables, no Bessel root-finder, no pulse-synthesis port),
   because Rust never computes any of the setup; it only consumes
   Julia's numbers, exactly like every existing per-kernel wiring already
   does. The acceptance test is then genuinely bit-identical (same input
   arrays, same Rust code path, run once from Julia's process and once
   from `luna-cli` — the only variable is which process is driving
   `native_step`), which is a real, checkable acceptance criterion, unlike
   option 1. **Trade-off:** it is not what item 14 literally asks for — a
   Julia session still has to run once to produce the dump, so this
   doesn't remove Julia from the workflow, only from *repeated* runs of an
   already-configured simulation. Useful for exactly the parameter-scan
   use case the rest of S6 targets (re-running one setup many times with
   different seeds/energies without paying Julia startup cost per run) —
   a real, if narrower, value proposition. **This is the only version of
   "a standalone CLI" that looked buildable at reasonable cost from this
   session's evidence**, if there's appetite for something in this space
   at all.

### Recommendation

**Do not build the CLI as specified in BACKLOG.md's current one-paragraph
item.** The setup-porting cost is materially larger than the item implies
— it duplicates, for a different reason, exactly the work
`ARCHITECTURE.md` §6a already classified as high-effort/low-value
("porting it buys nothing"), and at least one piece (`Aeff`'s Bessel-zero
root-finder + adaptive quadrature) is genuine new special-function surface
this crate doesn't have today, not a mechanical translation. Two more
pieces (pulse synthesis, shot noise) weren't even confirmed closed-form
this session. No current user of this fork has asked for a Julia-free
artifact; the WASM motivation the item cites is blocked on a separate,
larger FFTW/HDF5-in-WASM problem regardless of whether the CLI exists.

**If there is appetite for something in this space**, option 3
(dump-and-replay) above is the only shape this session's evidence
supports as a reasonably-scoped V1: it reuses the entire existing
native-port stepper unmodified, needs no new numerics, and has a genuine
bit-identical acceptance test. It is a different, narrower feature than
"standalone CLI" — recommend re-titling/re-scoping the backlog item if
this path is chosen, rather than silently redefining item 14.

**A well-argued no is treated as a fully successful outcome for this
research task** (per the task's own framing, mirroring
`PLANS.md` §2's parked-with-reasoning precedent) — this is
that outcome.

### What would change this recommendation

- A concrete user/downstream request for a Julia-free CLI or WASM demo
  (nothing currently in the repo motivates this beyond the backlog item's
  own suggestion-list origin — worth checking `SUGGESTIONS.md` for the
  original ask's context if this is revisited).
- If the still-open items (pulse synthesis, shot noise, the exact
  `PhysData.jl` gas-table portability) turn out to be smaller than
  `Aeff`'s Bessel/quadrature dependency suggests the whole path is —
  possible, since they weren't checked this session, but nothing found so
  far points that way.
- If the dump-and-replay alternative (option 3) is deemed worth building
  as its own, smaller, differently-named item — that would be a
  reasonable next step; it is not this item as written.

### Session limitations (explicit, per the interrupted research)

This pass was cut short mid-investigation by a scope change to free the
machine, partway through four parallel research threads. All four did
return by the time this doc was finalized (the setup-path trace, the
`amalthea/src/*.rs` inventory, the `Fields`/`PhysData`/`Output`/`Stats`
trace, and the config/eligibility/Cargo-mechanics check), and their
findings are folded into the tables and sections above with file:line
citations. The one item no thread reached before the cutoff is
`Interface.jl`'s `makenoise` (shot noise construction) — left as an
explicit **OPEN** item above rather than inferred. Given the convergent,
mutually-reinforcing findings from three independent threads (the
CoolProp dependency, the `dispersion.rs`/`grid.rs` "already-in-Rust but
not on this codepath" pattern, and the dump-and-replay alternative being
independently proposed by two separate threads), the overall recommendation
below is reasonably well-supported despite the early cutoff — but
`makenoise` and `AdkIonizationRate`'s constant provenance (noted inline
above) should still be checked before treating this as a closed
investigation.


---


## 5. Native multi-mode `StepIndexMode` (BACKLOG Phase I item 5)

Status: **Feasibility studied, not built. Recommend against building now — a
value/priority call, not a difficulty finding.** Unlike §4's CLI item, there
is no hard external dependency blocking this: no root-finder needs porting
(the crux fact below), the crate already binds the same `libcubature`/FFTW
this would reuse, and the net new surface is one special function plus a
parameter-shape widening — roughly a Phase-5-sized, 1-2 day slice, not a
multi-week project. It stays parked because (a) nothing in the repo
currently constructs this specific configuration (`prop_stepindex` is
single-mode only; multi-mode `StepIndexMode` only reaches `TransModal`
through `prop_capillary(...; modes=[m1,m2,...])`, an unusual combination —
solid-fibre modes inside a gas-capillary high-level entry point — that no
example or test exercises today), and (b)
`docs/dev/native-port/ARCHITECTURE.md` §6b already classifies exactly this
row of the support matrix as "ordinary numerics that could be ported... but
effort/value rules them out, not feasibility" — this write-up confirms that
classification rather than overturning it. **If a concrete consumer shows
up, this is a clean, boundable yes** — see "If someone picks this up" below
for the exact narrow scope and first steps.

### 1. What the native modal RHS actually needs from a mode (traced, not assumed)

`native_set_modal_params` (`amalthea/src/native.rs:5613`) takes, per mode:
`a` (one shared scalar radius), `unm`, `inv_sqrt_n` (`= 1/√N(m,z=0)`,
precomputed in Julia), `order` (`Int32`), `kind` (`u8` code 0/1/2 for
HE/TE/TM), `phi`, plus one shared `towin`/`kerr_fac`/`nlfac` array — see
`src/RK45.jl:1684-1791`. No Bessel-zero, root-find, or normalization math
crosses the boundary; only the already-solved scalars do.

The per-node hot loop (`modal_pointcalc`, `native.rs:1942`) confirms my
reading exactly: the mode field is synthesized as

```rust
let x = r * ro.modal_unm[m] / ro.modal_a;
let base = jn(ro.modal_order[m], x) * ro.modal_inv_sqrt_n[m];
let (ax, ay) = mode_angle_xy(ro.modal_kind[m], ro.modal_order[m], ro.modal_phi[m], theta);
// Ex = base*ax, Ey = base*ay
```

i.e. **exactly the factored form the task description predicted**:
`J_order(x)·(ax,ay)`, with `(ax,ay)` a closed-form trig function of `θ`
computed in Rust (`mode_angle_xy`, `native.rs:2988`) and `x` a linear
rescale of `r` by two precomputed-in-Julia scalars (`unm`, `a`). `modal_a`
does double duty here: it is *both* the cubature integration bound
(`pcubature_v(fdim, ..., 0.0, self.modal_a, ...)`, `native.rs:1909-1921`)
*and* the mode's own field-argument scale (`r * unm / a` above, and the
`r <= 0 || r >= modal_a → 0` early-out at `native.rs:1949`). For Marcatili
those two roles coincide (the mode is genuinely zero outside the capillary
core, `radius(m,z)`) — this coincidence is Marcatili-specific, not a
general property of `modal_a`, and it is exactly where §2 below breaks.

Normalization (`N(m)`) never calls a Bessel function inside Rust at all —
`MarcatiliMode` overrides the generic `Modes.N` with a closed form
(`Capillary.jl:285-288`), and Julia precomputes `1/√N` once, per mode, at
setup. This is why Phase 5's stated tolerance ceiling is set by `jn`'s
agreement with `SpecialFunctions.besselj`, not by any normalization
integral (MATH.md §3.3, TESTING.md §4).

### 2. How different `StepIndexMode`'s field actually is

`field(m::StepIndexMode, xs; z=0, ω=wlfreq(1030e-9))`
(`src/StepIndexFibre.jl:265-276`) is Snyder & Love 1983 Table 12-3, not a
Marcatili-shaped formula at all:

```julia
f1, f2, u, w, v = f1f2(radius(m,z), ω/c, m.coren(ω,z=z), m.cladn(ω,z=z), neff(m,ω;z=z), m.n)
a1 = (f2 - 1)/2 ; a2 = (f2 + 1)/2
fv = m.parity == :even ? cos(m.n*θ) : sin(m.n*theta)   # NB: `theta`, not `θ` — see below
gv = m.parity == :even ? -sin(m.n*θ) : cos(m.n*θ)
R = r/radius(m,z)
Er, Et = abs(R) <= 1.0 ? corefields(m.n,u,R,a1,a2,fv,gv) : cladfields(m.n,u,w,R,a1,a2,fv,gv)
SVector(Er*cos(θ) - Et*sin(θ), Er*sin(θ) + Et*cos(θ))
```

Contrast with Marcatili (`Capillary.jl:271-283`), which returns `(Ex,Ey)`
directly from one closed-form trig expression with no radial branch and no
polar-to-Cartesian rotation step. `StepIndexMode` differs in every
structural respect that matters for a port:

- **Two radial branches, not one.** `corefields` (Bessel **J**, orders
  `n-1`/`n+1`, evaluated at `u·R`) for `R ≤ 1`; `cladfields` (modified
  Bessel **K**, same orders, at `w·R`) for `R > 1`. Marcatili has no
  cladding branch — the mode is defined (and zero) only inside the core.
- **Wider domain.** `dimlimits(m::StepIndexMode) = (:polar, (0,0),
  (10*radius(m,z), 2π))` (`StepIndexFibre.jl:211`) vs. Marcatili's
  `(radius(m,z), 2π)` (`Capillary.jl:268`) — the field is genuinely
  evaluated (and integrated, for `N`/`Aeff`) out to 10 core radii into the
  cladding, not cut off at the core wall.
- **A real (Er,Eθ)→(Ex,Ey) rotation**, not a single closed-form Cartesian
  expression — `mode_angle_xy` has no equivalent step because Marcatili's
  formula is already Cartesian by construction.
- **A pre-existing bug in the `:odd`-parity branch**, found while reading
  this: line 271 above reads `sin(m.n*theta)` — lowercase `theta`, not the
  destructured `θ` (line 267 binds `θ`, never `theta`) — so `parity=:odd`
  throws `UndefVarError` today, on the Julia oracle, independent of any
  native work. No test in the repo exercises `parity=:odd` (confirmed:
  `test_interface.jl`'s only `StepIndexMode` test and `prop_stepindex`'s
  default both use `parity=:even`). This is a reason to scope any port to
  `:even` only, not a native-specific finding — `:odd` has no working
  oracle to validate against until this upstream bug is fixed.

### 3. The ω-dependence question — traced, and it is the single biggest simplification

`field`'s `ω=wlfreq(1030e-9)` default keyword, plus its own
`# TODO: how do we handle wavelength dependence?` comment, look like an open
design question. Tracing the actual call chain shows **Julia's own modal
pipeline never resolves it** — every caller invokes `field`/`Exy` without
an `ω` argument, so the keyword default is silently load-bearing everywhere,
for every mode type, not just `StepIndexMode`:

- `Modes.field(m::AbstractMode; z=0) = (xs) -> field(m, xs, z=z)`
  (`Modes.jl:48`) — no `ω`.
- `Modes.N` (`Modes.jl:55-66`) calls `field(m, z=z)` → the closure above.
- `Modes.Exy(m, xs; z=0.0) = field(m, xs, z=z) ./ sqrt(N(m, z=z))`
  (`Modes.jl:73`) — no `ω`.
- `Modes.ToSpace.to_space!` (`Modes.jl:491`), the function that actually
  drives `TransModal`'s per-node mode synthesis, calls
  `Exy(ts.ms[i], xs, z=z)` — no `ω`.
- `Modes.Aeff` (`Modes.jl:102-120`) uses `absE(m,z=z)` → `Exy(...)` → same
  chain, no `ω`.

So for **every** mode type reachable through `TransModal` (not a
`StepIndexMode`-specific carve-out), the *field profile itself* is always
evaluated at the fixed reference `ω = wlfreq(1030nm)`. For `MarcatiliMode`
this is invisible because its `field` has no `ω` parameter at all — the
weakly-guided capillary mode shape genuinely doesn't depend on frequency in
that model, only `neff(ω)`/`β(ω)` (evaluated separately, correctly,
per-frequency-bin, in `norm_modal`/the linop) do. `StepIndexMode`'s exact
Snyder & Love solution *does* have a real per-frequency mode shape (`u`,
`w` depend on `ω` through the dispersion relation) — but Julia's own
`TransModal` machinery never asks for it at any `ω` but the hardcoded
default, for every wavelength bin in the grid alike.

**Consequence for the port:** the native side only has to reproduce one
fixed `(u, w, a1, a2)` per mode — solved once, at one frequency, at setup —
not an `ω`-dependent field synthesized per grid bin. This collapses what
looked like "port a dispersion-relation root-finder into the RHS hot loop"
into "pass 4-6 more setup-time scalars per mode," exactly the same shape as
`unm`/`inv_sqrt_n` already are for Marcatili. **This is also a trap, not
just a simplification**: an implementer must reproduce this fixed-`ω`
behavior faithfully, including its physical inexactness, rather than
"fixing" it by making the native path genuinely `ω`-dependent. Native-only
`ω`-dependence would silently diverge from the Julia oracle with no
independent ground truth to justify the change (contrast Phase 7's β1,
which deliberately diverges from Julia but only after validating the new
value against an independent BigFloat truth — MATH.md §3.5, TESTING.md's
"deliberate divergence" tier). If the `# TODO` is ever resolved, it must be
resolved in Julia first — the oracle changes, then the port follows it,
never the other way round.

`Modes.N`/`Modes.Aeff` reach `field` the same no-`ω` way (confirmed above)
— no other call site in the low-level pipeline passes an explicit `ω`.

### 4. What new numerics Rust would actually need

**Reused, not new:** general-order Bessel **J** (`jn`, `diffraction.rs:102`,
Miller downward recurrence, already generalized past `n=1` for Phase E's
`TE`/`TM`/`HE_{n>1}` Marcatili support) covers the core-field Bessel J
evaluations (`besselj(n±1, u·R)`) directly — no new J-side code.

**Genuinely new: modified Bessel K, general integer order.** Confirmed
absent — `grep`ing the whole crate for `besselk`/`BesselK` returns nothing.
The cladding field needs `K_{n-1}`/`K_{n+1}` evaluated at `w·R` for
arbitrary `R ∈ (1, 10]` in the per-node hot loop (this cannot be
precomputed at setup — it varies with the cubature node's `r`, unlike
`u`/`w` themselves). Unlike `J_n` (which needs a *downward*-stable
recurrence because it decays), `K_n` is the numerically easier direction —
it is stably computed via the standard *upward* three-term recurrence
seeded from `K_0`/`K_1` (rational/Chebyshev approximations, e.g.
Abramowitz & Stegun 9.8.5-9.8.8 or Numerical Recipes' `bessk0`/`bessk1`),
since `K_n` grows (not decays) with order and the recurrence amplifies
error in the numerically safe direction. This is precedented work for this
crate — `j0`/`j1` (`diffraction.rs:36-84`) are already from-scratch
rational/power-series approximations of exactly this kind — but it is a
genuinely new special function, not a reuse.

**Can `u`/`w`/`v` (and more) be precomputed in Julia and passed as
constants?** Yes, and further than just `u`/`w`/`v`. Tracing exactly what
`field` computes and which pieces are `r`/`θ`-dependent (must run per
cubature node, in Rust) versus not (fixed once `ω`, `a`, `n`, `z` are fixed
— i.e. everything, given §3's finding that `ω` never varies):

| Quantity | Depends on `(r,θ)`? | Where it can live |
|---|---|---|
| `u`, `w` (dispersion-relation solve, `Roots.find_zeros` inside `findneff`) | no | Julia, precomputed once per mode |
| `v` | no — and unused after `f1f2` returns it (`field` never reads it) | dead value, doesn't need to cross FFI at all |
| `a1 = (f2-1)/2`, `a2 = (f2+1)/2` | no | Julia, precomputed once per mode |
| `j_u = besselj(n, u)`, `k_w = besselk(n, w)` (the *normalizing* denominators in `corefields`/`cladfields`) | no — `u`,`w` are fixed scalars | Julia, precomputed once per mode (Julia already has `SpecialFunctions.besselk` for this — no new Julia-side code needed either) |
| `besselj(n∓1, u·R)`, `besselk(n∓1, w·R)` | **yes** | must run in Rust, per node |
| `fv`, `gv` (parity-dependent `cos`/`sin` of `n·θ`) | yes | Rust, per node (cheap trig, same shape as `mode_angle_xy` already does) |
| the final `(Er,Eθ)→(Ex,Ey)` rotation | yes | Rust, per node |

So **no root-finder ports to Rust at all** — `find_zeros`/`findneff` stays
exactly where the accel-spline machinery already keeps it, in Julia, run
once per mode at setup (this is also why `test_interface.jl`'s
`StepIndexMode` test warns to always pass `accellims` for a real
propagation — that machinery exists for the `neff(ω)` sweep used
elsewhere, e.g. dispersion/`Stats.default`, not for this single-`ω` field
evaluation, but confirms the root-find is a known, already-mitigated setup
cost independent of this design). Per mode, Julia would hand Rust roughly
7 new scalars (`a_core`, `u`, `w`, `a1`, `a2`, `j_u`, `k_w`, a `parity` flag,
`n`) alongside the existing `inv_sqrt_n`/`order`/`kind`/`phi` — the same
shape of addition Marcatili's own `unm`/`inv_sqrt_n` already are, not a
new category of FFI payload.

**The one real structural (not just numerical) change: `modal_a` must
split into two radii.** Per §1, `modal_a` today is simultaneously the
cubature upper bound *and* the mode's field-argument radius
(`x = r·unm/a`) *and* the "return zero beyond here" cutoff — a coincidence
that only holds because Marcatili's mode is exactly zero outside its core.
`StepIndexMode` needs **two** distinct radii: `a_core` (core/clad branch
selector, `R = r/a_core`) and `a_outer = 10·a_core` (the actual cubature
bound, from `dimlimits`). `native_set_modal_params`'s signature and
`modal_pointcalc`'s cutoff/scaling logic both need widening for this — a
real (if small) change to the function's parameter shape and its hot-loop
branch structure, not a guard-only relaxation. Confirmed by grepping every
use of `self.modal_a`/`ro.modal_a` in `native.rs`: exactly the two roles
above, both currently assuming they're the same number.

### 5. Contrast with the sibling task (why this is not the same easy category)

`ZeisbergerMode`/`VincettiMode` (`src/Antiresonant.jl` `@eval` loops at
`:126` and `:381`) **delegate** `field`/`N`/`dimlimits` straight through to
a real, wrapped inner `MarcatiliMode` — their mode profile *is*
Marcatili's, bit-for-bit, by construction, not merely "similar." The
concurrent guard-relaxation for that case is exactly that: relax
`RK45.jl`'s `isa MarcatiliMode` check to also accept the wrapper types
(and unwrap `.m` before extracting `unm`/`kind`/`n`/`ϕ`) — the *existing*
`modal_pointcalc`/`mode_angle_xy`/`x = r·unm/a` Rust code runs completely
unmodified, because the underlying math genuinely is Marcatili's math.

`StepIndexMode` has no such inner `MarcatiliMode` and no delegation — §2
above shows its field formula is structurally unrelated (two radial
branches vs. one, Bessel K vs. no Bessel K at all, a genuine polar-to-
Cartesian rotation vs. a single closed-form Cartesian expression, a
different — and wider — integration domain). **The same guard line cannot
be widened to cover it**; supporting `StepIndexMode` needs a second,
parallel field-synthesis code path in Rust (new params, new per-node
branch, one new special function), not a relaxation of the existing one.
This is the single most useful fact this document settles: do not assume
the Zeisberger/Vincetti guard relaxation (landing concurrently with this
research) incidentally covers `StepIndexMode` too — it does not, and
cannot, by construction.

### 6. Verification strategy, if built

Two-tier equivalence per TESTING.md §4:

- **Single-step tier: expect ~1e-10, Phase-5-shaped.** Node placement is
  bit-identical (same `libcubature` binary, unchanged). The floor is set by
  Rust's new `besselk` agreeing with `SpecialFunctions.besselk` — verify
  this **standalone, before writing any native.rs code**, exactly like
  Phase 5 verified `j0` against `SpecialFunctions.besselj` first
  (MATH.md §3.3: "~1.5e-15 max absolute error... verified... not
  assumed"). Range to check: `w·R` for `R ∈ (1, 10]` at realistic `w`
  (order ~1-10 for typical step-index geometries) — this is the number
  that sets the honest tier to assert, not a guessed 1e-10.
- **Full-solve tier: ~1e-6 floor (fixed `max_dt=min_dt=dt`), per the
  standard discipline** (TESTING.md §3) — sidesteps adaptive-path
  divergence, isolates state accumulation.
- **Non-vacuousness, mirroring Phase 5's own lesson (MATH.md §3.3, "not
  skipped"):** use **two** co-eligible `StepIndexMode`s (different `n`/`m`,
  e.g. `HE11`+`HE12`-analogues) so the `to_space!` sum-over-modes matmul and
  the back-projection matmul are genuinely exercised — a single-mode test
  would leave both matmuls implicitly untested, exactly the Phase 5
  precedent this doc's task framing points at. Independently assert (before
  trusting the Rust-vs-Julia comparison) that inter-mode coupling actually
  moves energy between modes by a margin unmistakably above the FP floor —
  same two-part structure Raman's gate test used (MATH.md §5.3) after a
  first attempt at a Raman gate test passed for the wrong reason (an
  exact-zero effect, not a genuine null result).
- **OPEN, verify at implementation time, does not block this write-up:**
  whether `prop_capillary(...; modes=[stepindex1, stepindex2])` — a solid
  step-index-fibre mode basis inside a gas-capillary high-level entry
  point — actually constructs a well-formed, numerically sensible
  `TransModal` today (density/gas-fill semantics for a mode type that
  isn't gas-based are untested territory). If it doesn't construct
  cleanly, the equivalence test should build `TransModal` directly via the
  low-level API (`Modes.ToSpace`/`NonlinearRHS.TransModal`) instead of
  routing through `prop_capillary`, matching how several existing
  native-port tests already bypass the high-level entry points when the
  high-level combination isn't itself the thing under test.
- Scope the gate test (and any first implementation) to `parity=:even`
  only — §2's `theta`/`θ` typo means `:odd` has no working Julia oracle to
  validate against until that upstream bug is fixed independently of this
  work.

### If someone picks this up

1. **De-risk the one new special function first, in isolation.**
   Implement `besselk(order, x)` in `diffraction.rs` (or a new module) via
   upward recurrence from `K_0`/`K_1` rational approximations; write a
   standalone Rust unit test asserting agreement against
   `SpecialFunctions.besselk` (computed via a tiny throwaway Julia script,
   the same way `j0`/`jn`'s docstrings cite their verification) over
   `x ∈ (0, ~30]` (covers `w·R` for `R` up to 10 at realistic `w`). This
   single step sets the honest single-step tolerance tier for everything
   downstream and is almost all of the genuinely new work.
2. **Widen `native_set_modal_params`'s signature** to carry `a_core` (used
   for the `R = r/a_core` branch selector and the cubature's
   core/clad-transition point, not the outer bound) alongside a new
   `a_outer` (the `pcubature_v`/`hcubature_v_2d` domain bound,
   `= 10·a_core` from `StepIndexMode`'s own `dimlimits`) plus, per mode:
   `u`, `w`, `a1`, `a2`, `j_u`, `k_w`, a `parity` flag. Keep `unm`/existing
   Marcatili fields as-is (still used for co-propagating Marcatili modes in
   a mixed-type `TransModal` — check whether that combination needs
   supporting or can be rejected as out of scope for a first cut).
3. **Add a `StepIndexMode`-specific branch to `modal_pointcalc`** (or a
   parallel function selected by a per-mode type tag) implementing
   `corefields`/`cladfields`'s formula directly from §4's precomputed
   scalars plus the new `besselk`, followed by the `(Er,Eθ)→(Ex,Ey)`
   rotation — this is new Rust code, not a data-only change.
4. **Widen `src/RK45.jl`'s modal guard** (~line 1657) from `all(m -> m isa
   MarcatiliMode, modes)` to also accept `StepIndexMode`, dispatching to
   whichever native params-setup path matches each mode's concrete type;
   compute and pass the 7 new per-mode scalars from Julia (`f1f2`/`uwv`,
   already exported functions in `StepIndexFibre.jl`, reusable as-is for
   this purpose — no new Julia-side math needed, only new glue code calling
   already-existing functions and threading their outputs through the
   FFI call).
5. **Scope the first cut narrowly**, mirroring every prior phase's
   discipline: `parity=:even` only (§2), constant (non-tapered) radius
   only, Kerr-only to start (defer Raman — `modal_pointcalc`'s existing
   Raman block is written against the Marcatili scalar-field assumption
   and would need its own check for whether it generalizes unchanged),
   RealGrid only, `full=false` (radial-only cubature) only. Confirm the
   `prop_capillary(...; modes=[...])` reachability question (§6's OPEN
   item) before writing the equivalence test.
6. Follow `AGENTS.md` §3/§4 exactly: build the Rust lib, wire Julia, write
   the two-tier `@testitem tags=[:rust]` test, run the `rust` group plus a
   check for regressions in `sim-multimode`, and append a `PORT_LOG.md`
   entry recording both achieved tolerances and every gotcha found —
   in particular the `modal_a` split and the `theta`/`θ` typo, since a
   future reader will hit both again if they aren't written down here.

---

## 6. Beyond-Luna math options (BACKLOG Phase J item 6)

> **Status update 2026-07-25:** all three options are closed. The original
> feasibility record below recommended benchmarking 6.3, but measurement
> invalidated its short-support premise: support is ~4.15 ps / 76-86% of
> `n_time_over`, the real n=4096 case measured 0.98×, and projected
> end-to-end improvement was ~0.99-1.05×. The prototype was reverted.

Feasibility/design pass over the three items `native-port/MATH.md` §8 +
`SUGGESTIONS.md` items 15-17 grouped as "beyond-Luna math options": direct
DP5(4) embedded-error coefficients, direct PPT evaluation replacing the
spline LUT, and short-kernel overlap-save Raman convolution. Each is
individually assessed below against the β1 bar (`BETA1_ANALYTIC.md`): a
divergence from the Julia oracle is acceptable only with a derivation, a
ground truth that isn't Julia itself, a quantified error against that
ground truth, and a stated validation blast radius. This is a
feasibility/design pass, not an implementation — no Rust or Julia source
was changed.

| Item | Candidate | Verdict |
|---|---|---|
| 6.1 | Direct DP5(4) embedded-error coefficients (SUGGESTIONS #15) | **Recommend against — already implemented on both sides.** The backlog's own premise (`errest` computed as a runtime `y5−y4` cancellation) does not match the current code. Same class of finding as S5 item 3 ("backlog premise wrong"), not a genuine open design question. |
| 6.2 | Direct PPT evaluation replacing the spline LUT (SUGGESTIONS #16) | **Recommend against, as specified.** The accuracy gain is real but physically immaterial (LUT error is already far below anything the physics cares about); the cost is not — plasma is already a measured 24.5-40.5% of `rhs_radial` time on the *cheap* path, and direct evaluation is 1-3 orders of magnitude more expensive per call, with an unbounded tail (BigFloat adaptive quadrature) that cannot run in a hot loop at all. The stated secondary motivation (structurally eliminating an out-of-range segfault) is also moot — that segfault was already fixed by a cheaper, already-shipped guard. |
| 6.3 | Short-kernel overlap-save Raman convolution (SUGGESTIONS #17) | **Recommend against after measurement (2026-07-25).** The feasibility pass's assumed short support was wrong: support is ~4.15 ps / 76-86% of `n_time_over`; the real n=4096 case measured 0.98× and projected end-to-end improvement was ~0.99-1.05×. Correctness was acceptable, but the >1.4× performance bar was not. |

---

### 6.1 Direct DP5(4) embedded-error coefficients

**Verdict: recommend against — the code already does this.**

#### What the backlog item asserts

`MATH.md` §8.1 and `SUGGESTIONS.md` #15 both describe the problem as: "Luna
computes the DP5(4) embedded error as the difference of the 5th- and
4th-order solutions — a near-total cancellation," and propose replacing it
with "the estimate directly as `err = Σᵢ eᵢ·kᵢ` with precomputed
`eᵢ = b5ᵢ − b4ᵢ` coefficients (exact rationals, no runtime cancellation)."

#### What the code actually does

Neither side forms two full solution vectors and subtracts them.

- **Rust (`amalthea/src/native.rs`):** `DP_ERREST` (`native.rs:5889-5897`) is
  an array of *directly-typed rational literals* — `-71.0/57600.0`,
  `71.0/16695.0`, `-71.0/1920.0`, `17253.0/339200.0`, `-22.0/525.0`,
  `1.0/40.0` — computed once at compile time. The error estimate
  (`native.rs:4668-4710`, inside `native_step`) is `Σᵢ eᵢ·kᵢ` directly:
  `e0*k0 + e1*k1 + ... + e6*k6`. There is **no `DP_B4` array anywhere in
  `native.rs`** (confirmed by grep) — the accepted solution `yn` is formed
  only from `DP_B5` (the 5th-order weights, `native.rs:4622-4665`); a
  4th-order solution is never computed, let alone subtracted from the
  5th-order one.
- **Julia (`src/dopri.jl:14-18`):** `b5` and `b4` are each defined as
  `Float64`-rounded rational literals, and `const errest = b5 .- b4` is
  computed **once at module load** (a `const`, not recomputed per step).
  `RK45.jl:288-291`'s `step!` then accumulates `s.yerr += s.dt*s.ks[ii]*errest[ii]`
  — the same `Σᵢ eᵢ·kᵢ` direct-dot-product form, not a per-step `y5−y4`
  subtraction of full state vectors. `PreconStepper` (`RK45.jl:239`) reuses
  the same generic `step!`.

So both backends already implement "the standard, numerically superior
formulation" the item proposes. There is no runtime `y5−y4` cancellation to
remove from either hot loop.

#### The real (much smaller) discrepancy, and why fixing it doesn't help

The one genuine gap: Julia's `errest[i]` is computed via
`Float64(b5ᵢ_rational) − Float64(b4ᵢ_rational)` (double-rounded), while
Rust's `DP_ERREST[i]` is `Float64(eᵢ_rational)` (singly-rounded, from the
already-reduced fraction). Checked numerically (Python, reproducing both
computations bit-for-bit):

| Coefficient | Julia (`b5−b4`) | Rust (`DP_ERREST`, direct) | Match |
|---|---|---|---|
| E1 | −0.0012326388888888873 | −0.0012326388888888888 | 1 ULP off |
| E3 | 0.004252770290506136 | 0.0042527702905061394 | 1 ULP off |
| E4 | −0.036979166666666674 | −0.03697916666666667 | 1 ULP off |
| E5 | 0.05086379716981132 | 0.05086379716981132 | exact |
| E6 | −0.04190476190476192 | −0.0419047619047619 | 1 ULP off |
| E7 | 0.025 | 0.025 | exact |

4 of 6 nonzero coefficients differ by exactly 1 ULP (~1e-15 to ~1e-17
relative to the coefficient's own magnitude — the same order as the
FFTW/BLAS summation-order noise already documented as unavoidable, TESTING.md
§3). This is a genuine, tiny, **one-time** (not per-step) discrepancy
between the two backends' constants — but it is not the mechanism
described in TESTING.md §3. That mechanism is: the DP5(4)
embedded pair is constructed so its error estimate is, by design,
mathematically small whenever the true local truncation error is small —
which is exactly the regime a weakly-nonlinear early propagation step is
in. When the *true* `err` sits near the ~1e-15 floor, any independent
~1e-15-relative noise in the `kᵢ` themselves (from Julia's BLAS/FFTW vs.
Rust's Rayon-sequential summation order — an unrelated, unavoidable source,
same TESTING.md §3) dominates the signal, producing the documented ~20%
relative swings and the resulting adaptive-path divergence. That mechanism
lives entirely in the `kᵢ` (the RHS evaluations), not in how the fixed
`eᵢ` constants are computed or represented — and no reformulation of the
coefficients touches it.

**Concretely: aligning Julia's `errest` to Rust's directly-typed rational
literals** (a one-line, free, zero-runtime-cost change — replace
`errest = b5 .- b4` with the reduced-fraction literals, mirroring
`DP_ERREST`) **would close the ~1e-15-relative constant gap without
addressing the actual, much larger, and irreducible source of divergence.**
It is available and harmless, but should not be sold as "dissolving the
fixed-step test discipline" — it doesn't, because the dominant noise
source it leaves untouched (cross-backend `kᵢ` summation-order noise,
amplified by an intrinsically tiny true `err` for smooth problems) is
unrelated to coefficient precision.

#### Acceptance test / ground truth, if the micro-fix were made anyway

Not a "more correct than Julia" claim in the β1 sense — both constants are
already accurate to their own last bit; this is purely a
bit-for-bit-alignment question. Ground truth: the exact rational value of
each `eᵢ`, computed once and compared to both backends' current constants
(the table above already does this). No BigFloat/analytic derivation
needed — the "ground truth" is exact rational arithmetic, trivially exact.

#### Validation blast radius

Because the micro-fix changes a controller input (`err`) used by every
adaptive (non-fixed-`dt`) test, it is technically downstream of the entire
suite (Phase 8's gate: 46590 pass / 12 broken, 46602 total,
`TESTING.md` §4). In practice: the perturbation (~1e-15 to ~1e-17 per
coefficient) is smaller than the FFTW/BLAS run-to-run noise floor
(~2e-8, TESTING.md §3) already tolerated by every full-solve test, so no
currently-passing assertion is expected to flip. The honest statement is
"technically all ~46.6k assertions are downstream of the step controller;
practically none should move, because the change is smaller than noise
already priced into every tolerance" — not "zero blast radius." Given the
fix buys nothing for the actual documented failure mode, this doesn't
clear the bar for spending a validation pass on it.

---

### 6.2 Direct PPT evaluation replacing the spline LUT

**Verdict: recommend against, as specified** (replacing the LUT with a
per-call direct evaluation in the hot RHS loop). Below is the accuracy
case, the cost case, and the one narrower variant that might still be
worth a bench — restated as an open question with an explicit measurement
gate, not a recommendation.

#### What's being proposed

`amalthea/src/ionization.rs`'s `PptIonizationRate` evaluates a natural
cubic spline fit to `ln(rate)` over `|E|` (`CubicSplineLUT`, built from
`N=2^16` knots by default — `src/Ionisation.jl:533`'s
`IonRatePPTAccel(...; N=2^16, ...)` — with a strict lower-bound cutoff
`e_min` and a clamp-not-error policy above `e_max`,
`ionization.rs:242-289`). Julia's own `IonRatePPTAccel` (`Ionisation.jl:480-518`)
is the same idea one level up — a `Maths.CSpline` fit to the same
log-rate data, cached to disk (`~/.luna/pptcache`, `Ionisation.jl:528-570`)
so the expensive fit is amortized across process launches. The item
proposes evaluating the true PPT series (`IonRatePPT`, `Ionisation.jl:367-422`)
directly on every call, on both sides, removing interpolation error
entirely.

#### Accuracy argument: real, but immaterial

Evaluating the PPT formula directly is unambiguously "more correct" than
interpolating a spline through it, in the same direction as β1 (Rust
computing something exact instead of an approximation). But unlike β1,
where Julia's FD error against the true derivative was ~1e-12 and
accumulated *coherently* over a broadband, long-propagation to a physically
meaningful ~1e-4–1e-7 full-solve effect, the LUT here is fit at
`N=2^16` = 65536 knots in log-space over the field-strength axis. A
natural cubic spline at that knot density interpolates a smooth,
monotonic-ish function (`IonRatePPT` output) to an error far below any
physical tolerance the simulation carries elsewhere (this is exactly why
`TESTING.md` §2 classifies "LUT/spline interpolation" as its own
~1e-8-tier bucket, already tighter than the ~1e-6 floor tier most
full-solve tests live at). There is no evidence, measured or structural, of
a coherent, propagation-scale error mechanism here the way there was for
β1 — the interpolation error is uncorrelated, essentially white noise
across the field-strength axis, at a magnitude below the noise floor the
suite already tolerates. **"More correct" is true; "buys anything" is not
demonstrated,** which is the opposite of β1's case.

#### Cost argument: this is where it fails

`amalthea/src/ionization.rs`'s `PptIonizationRate::rate` today is a binary
search (`~log2(65536)≈16` comparisons) plus a cubic evaluation
(`a + dx*(b + dx*(c + dx*d))`, ~6 flops) — call it O(10ns) per grid point,
per stage, and it vectorizes/parallelizes trivially (`rate_vector`,
`ionization.rs:291-306`, with an optional GPU path).

The PPT formula it replaces (`Ionisation.jl:367-422`) is materially more
expensive, and in its default configuration has an **unbounded** tail:

- `sum_integral` defaults to `false` (`Ionisation.jl:347-348`), meaning the
  rate is not the closed-form integral approximation but an explicit
  series summed via `Maths.converge_series` to `rtol=1e-6`
  (`Ionisation.jl:409-413`) — an iteration count that depends on the
  Keldysh parameter `γ` and isn't bounded a priori.
- Each series term calls `φ(m, x)` (`Ionisation.jl:427-461`), which for
  `m=0` is a Dawson-function evaluation, for `m≠0, x≤26` is a confluent
  hypergeometric function (`pFq`) times gamma functions, and **for
  `m≠0, x>26` falls back to adaptive quadrature (`hquadrature`) over a
  `BigFloat` integrand** (`Ionisation.jl:453-459`). That last branch is
  categorically impossible to run in a Rust hot loop without either
  reimplementing arbitrary-precision arithmetic and adaptive quadrature in
  Rust (a large, separate porting project with no existing primitive to
  reuse — `cubature.rs`'s `libcubature` binding is `f64`-only) or accepting
  silent divergence from Julia's answer exactly in the regime it was added
  to handle.
- Even the cheaper `sum_integral=true` closed-form variant
  (`Ionisation.jl:407`, `s = sqrt(π)*factorial(mabs)*β^mabs/...`) requires
  several `pow`/`exp`/`asinh`/`sqrt`/`gamma`-adjacent evaluations per call
  — call it conservatively 20-30 transcendental-function-class operations,
  each tens of ns, i.e. **~0.5-1.5µs per call**, a rough 50-150x per-call
  slowdown versus the spline even before counting the accuracy cost of
  using a cheaper formula than Julia's own default oracle uses (see below).

The plasma path is not a cold path: `apply_plasma_radial`/the mode-averaged
plasma step calls the ionisation rate once per time-domain grid point,
every RHS stage, every accepted-or-rejected step. Measured
(`docs/dev/BACKLOG.md`, S2 Phase 2 item 2, `Instant`-based profiling,
add/measure/revert discipline): **plasma is 24.5-40.5% of `rhs_radial`
wall time today, on the cheap spline path**
(N=32 r-points: 40.5%; N=128 r-points: 24.5%). A 50-150x per-call slowdown
on a term that is already a quarter-to-two-fifths of RHS time would not
shave a few percent off a solve — it would make plasma-enabled propagation
dominated by ionisation-rate evaluation, likely a multi-x regression on
total wall time for exactly the configs (strong-field, plasma-heavy) where
the native port's performance case matters most. And that estimate is for
the *cheap* variant; the *default* (`sum_integral=false`, unbounded series
+ occasional BigFloat quadrature) is not boundable at all — it cannot be
given a worst-case per-call cost, which alone disqualifies it from a
allocation-free, real-time-budgeted hot loop.

There is also a version-mismatch problem baked into "replace the LUT with
direct evaluation": if the *cheap* (`sum_integral=true`) formula is used
for speed, that is no longer the same ground truth the LUT was fit to
(which uses Julia's default `sum_integral=false`) — so switching would
trade a well-characterized, sub-noise-floor interpolation error for an
uncharacterized, physically real "neglects the multiphoton thresholds"
approximation error (the docstring's own words, `Ionisation.jl:285-286`).
That is not obviously a net accuracy win, and is not the β1 pattern
("more correct, unambiguously") at all.

#### The stated secondary motivation is already moot

`SUGGESTIONS.md` #16 and `MATH.md` §8.2 both cite "structurally eliminates
the out-of-range segfault (BACKLOG Phase J item 2)" as a benefit. That
segfault is **already resolved** (`ARCHIVE.md`, Phase J archived item 2,
"Resolved 2026-07-09"): the root cause was a NaN/±inf comparison gap (IEEE
754 makes every comparison with NaN false, silently falling through both
the `< e_min`/`> e_max` guards), fixed by an explicit `is_finite()` check
in both `CubicSplineLUT::evaluate` and `PptIonizationRate::rate`
(`ionization.rs:242-289`), backed by 11 new Rust unit tests
(`ionization.rs:449-591`, including `ppt_non_finite_inputs_never_panic`,
`ppt_extreme_sweep_never_panics`) sweeping ±1e10× the fitted range in both
signs without a panic. The LUT already has no fitted-range-based failure
mode left to eliminate; a direct-eval rewrite would not be closing an open
safety gap, it would be redundant with a cheaper fix already shipped.

#### Acceptance test / ground truth, if pursued anyway

The direct sum against a `BigFloat` evaluation of the same series (as
`SUGGESTIONS.md` #16 itself proposes) is the right ground truth *for the
accuracy question* — but accuracy was never the blocker here. Cost is. Any
future revisit should lead with a Criterion microbenchmark of
`IonRatePPT`-direct (both `sum_integral` settings) against
`PptIonizationRate::rate`, at the actual per-RHS-call rate (once per
`n_time × n_r` point, or `n_time` for mode-averaged), gated the same way
S5 item 1's mixed-precision spike was: **measure first, in a
timeboxed/reverted benchmark, before writing any production code**, against
an explicit threshold (e.g. "total plasma-path time must not exceed
current + X% of a representative solve's wall time" — pick X based on
how much of the native port's advertised speedup budget plasma is allowed
to consume, not an arbitrary number invented here).

#### Validation blast radius

If measurement somehow cleared the cost bar (unlikely given the analysis
above, and only conceivable for the `sum_integral=true` variant with a
hard cap disallowing the `m≠0,x>26` BigFloat branch — i.e., a genuinely
different, narrower formula than Julia's default, which would itself need
its own accuracy sign-off before being called a drop-in replacement): every
plasma-enabled test in `sim-propagation`, `sim-multimode`, and the `rust`
group's ionisation-specific tests (`test_ionisation_rust.jl`) would need
re-validation at whatever tier the new method/ground-truth pairing
justifies — likely the "method/spline" ~1e-8 tier stays, since both old
and new paths interpolate or approximate the same underlying physics, just
via a different intermediate representation.

---

### 6.3 Short-kernel overlap-save Raman convolution

**Verdict: recommend, narrowly scoped to pad-shortening — not full
block-based overlap-save.**

#### Scope: which Raman kernel this touches

There are two distinct native Raman kernels (`MATH.md` §5.3, §8.4):

1. The **default carrier-field path** (`raman.rs`'s
   `TimeDomainRamanSolver`, an explicit exponential-integrator ADE
   solve) — already O(N), allocation-free, no FFT at all. **Out of scope**
   for this item; there is no convolution to shorten.
2. The **intermediate-broadening `:SiO2` path** (`native.rs`'s
   `raman_fft_e2`/`raman_fft_hw`/`raman_fft_plan`, `native.rs:301-325,
   1490-1523`, wired via `native_set_raman_fft_params`) and its Julia
   counterpart `RamanPolarEnv` (`Nonlinear.jl:327` onward) — both use a
   **full c2c FFT over a zero-padded double-length grid**
   (`2·n_time_over`), every RHS call. This is the one the item, and BACKLOG
   open remainder "Phase J.3," both target.

#### Why the grid is doubled today, and why truncation is safe in principle

Luna's own comment (`Nonlinear.jl:443-447`) explains the doubling: it gives
an "accurate full convolution between the full field grid and the full
extent of the impulse response function, with no truncation of the
response function... this is safe, until we come up with [something more
efficient]." For the SiO2 intermediate-broadening (Hollenbeck & Cantrell
Gaussian-damped) response, `h ≈ 0` beyond roughly 100 fs on a
multi-picosecond simulation grid — already noted as the reason a stale-tail
bug in the padded buffer was numerically invisible in every existing test
(`ARCHIVE.md`, Phase I archived item 1). That is the concrete basis for
truncating the kernel: measure the index `M` where `|h|` drops below (say)
a few ULPs of its peak in `f64`, and use a pad of `~n_time_over + M`
instead of `2·n_time_over`.

#### Decomposing the actual speedup — the "overlap-save" name overclaims

The naive framing ("kernel is a small fraction of the grid → convolution
gets proportionally cheaper") is wrong because FFT cost is `O(N log N)`,
not `O(N)`, and there are two structurally different ways to exploit a
short kernel:

- **Pad-shortening only (recommended here):** keep a single FFT per RHS
  call, but size the zero-pad to `n_time_over + M` (rounded to an
  FFT-friendly length) instead of `2·n_time_over`. This is a **clean,
  low-risk ~2x** in the typical case where `M ≈ n_time_over` shrinks the
  transform length by roughly half — no algorithmic change, same
  convolution theorem, same single resident FFTW plan (just shorter),
  same code shape as the existing `raman_fft_plan`. It **stacks
  multiplicatively** with item J.3's r2c/c2r halving (also ~2x, from using
  a real-valued transform instead of c2c on data that's real in both
  domains) — combined, roughly **~4x** on this specific kernel.
- **Full block-based overlap-save** (many short FFTs, one per
  `M`-sized input block, standard fast-convolution machinery): adds only
  the *additional* `log(N)/log(M)` factor on top of the above — for
  realistic `M/N` ratios here (kernel maybe 5-10% of the padded grid),
  that's roughly **another 1.3-1.5x**, at materially higher implementation
  complexity (block bookkeeping, save/discard logic, edge handling at
  segment boundaries) and more surface area for a correctness bug.

**The bulk of the achievable win is pad-shortening alone.** Full
block-based overlap-save is a real but much smaller additional
multiplier for a lot more code — worth deferring until pad-shortening
plus J.3's r2c/c2r halving are landed and measured, not worth bundling into
the same change.

#### Relationship to item J.3 (r2c/c2r halving)

**Complementary, not superseded by or exclusive with it.** J.3 attacks the
*representation* of the transform (complex-valued FFT on real-valued data →
real-valued FFT, same length, ~2x from skipping the redundant
conjugate-symmetric half). Pad-shortening attacks the *length* of the
transform (shorter effective kernel → shorter pad → smaller `N` in the
`O(N log N)` cost, another ~2x). Neither subsumes the other; a combined
r2c/c2r-on-a-shortened-pad implementation captures both multipliers
(~4x) with one coordinated change, and is a natural single unit of work
alongside — or immediately following — whichever agent lands J.3, so the
two don't produce a merge conflict on the same `native.rs` FFT-setup code.

#### Why this one, uniquely among the three, need not diverge from the oracle

Items 6.1 and 6.2 either found nothing to change (6.1) or would need a
genuine, physically real accuracy/cost tradeoff against the Julia oracle
(6.2). Item 6.3 is different in kind: **if the truncation cutoff `M` is
chosen so that everything discarded is below the f64 noise floor relative
to the kept kernel's peak, the truncated convolution and the full-grid
convolution are the same computation to within noise — not a "more
correct than Julia" divergence in the β1 sense, but a "provably
equivalent to the existing native SiO2 kernel and to `RamanPolarEnv`,
just computed over a shorter buffer" claim.** The ground truth is the
existing full-double-length-grid convolution (Rust-vs-Rust, or
Rust-vs-Julia's `RamanPolarEnv`), not a BigFloat/analytic derivation — a
materially easier bar than β1's, precisely because nothing here is
claimed to be *more accurate than Luna's physics*, only *cheaper to
compute the same physics*.

Two implementation choices follow from this:

- **Truncate only where measured, per-material, at setup** — not a fixed
  cutoff. `MATH.md` §8.5's own framing ("checked at setup, falling back to
  the full double grid otherwise") is right: compute `M` from the actual
  `h` array being used (SiO2's specific Gaussian-damping constants,
  already resident), not a hardcoded 100fs guess, so the mechanism is
  correct for any future material with a longer-tailed response.
- **If the cutoff is chosen conservatively enough that truncation error is
  below f64 noise, both `RamanPolarEnv` (Julia) and the native `:SiO2`
  kernel can adopt the shorter pad in the same commit**, preserving exact
  bit-parity between them (same discipline `SUGGESTIONS.md` #15 correctly
  insists on for the DP5(4) coefficients: land both sides together). This
  keeps the change inside the *existing* SiO2 equivalence tier
  (`~1e-6`-ish, FFT-method class, `TESTING.md` §2) rather than opening a
  new "deliberate divergence" tier.

**Hard boundary (already correctly stated in `MATH.md` §8.5, repeated
here for completeness):** do not go further and fit a recursive/IIR filter
to the Gaussian-damped response to avoid the FFT altogether — that is the
multi-SDO approximation trap `ARCHIVE.md`'s Phase I item 2 explicitly
rules out ("prefer analytic over LUT/fit-the-noise").

#### Acceptance test / ground truth

Rust-vs-Rust (truncated-pad kernel vs. the existing full-`2·n_time_over`
kernel, same inputs, single RHS evaluation) at whatever tier the measured
truncation error justifies — expect ~bitwise-to-reassociation
(`< 1e-13`) if the cutoff is chosen conservatively per the discussion
above, since the discarded tail is defined to be below the f64 noise
floor. If Julia's `RamanPolarEnv` is changed in the same commit, the
existing native-vs-Julia SiO2 full-solve test keeps its current tolerance
tier unchanged (fixed-step discipline per `TESTING.md` §3, since any
transform-length change alters summation order).

#### What to measure before implementing

1. **The effective kernel length `M`** for the SiO2 response actually used
   in the test suite and in representative user configs: the smallest `M`
   such that `max(|h[M:]|) < ε · max(|h|)` for `ε` a few ULPs of `f64`
   (e.g. `1e-15`-`1e-14` relative). This single number decides both
   pad-shortening's multiplier (`M / n_time_over`, roughly) and whether
   full block-based overlap-save's extra `log(N)/log(M)` factor is worth
   its complexity — if `M` turns out close to `n_time_over` (i.e. the
   response barely decays on the grid), there is little to gain and this
   item should be shelved for that config.
2. **A wall-clock benchmark of the shortened-pad FFT vs. the current
   `2·n_time_over` FFT**, isolated (Criterion, add/measure/revert
   discipline per S1.6/S5.1), to confirm the ~2x (or combined ~4x with
   r2c/c2r) actually materializes on this codebase's FFTW binding and
   plan-reuse pattern, before committing to a production change.

#### Validation blast radius

Narrow by construction: only the `:SiO2`/`RamanPolarEnv` path is touched
(`prop_gnlse(...; ramanmodel=:SiO2)`'s reachable configs, per `native.rs`'s
own comment at `native.rs:5516-5519`). The default carrier-field SDO
path, every Kerr-only/plasma-only config, and every other geometry are
untouched. If both Julia and Rust change together (recommended), the
existing SiO2-specific tests are the entire blast radius — no
suite-wide adaptive-step-path perturbation the way 6.1's micro-fix would
cause, because the *result* is designed to be numerically unchanged, only
the FFT length differs.

## 7. 2026-07-27 CI and resume-queue repair

This section is the design record for BACKLOG items 6 and 11. It supersedes
item 6's initial diagnosis and records the bounded CI mitigation before either
source or workflow code changes.

### 7.1 `full=true` + npol=2 + plasma `DimensionMismatch`

**Corrected diagnosis: this is an example-construction bug plus a missing
input-shape diagnostic, not a `TransModal`/Cubature algorithm defect.**

`Nonlinear.PlasmaCumtrapz(t, E, ratefunc, ionpot)` deliberately allocates its
`phase`, `J`, and `P` scratch arrays with `similar(E)`. The failing example
requests `components=:xy`, so `TransModal` passes an `(n_time, 2)` field to
`PlasmaVector!`, but it constructs the response with
`PlasmaCumtrapz(grid.to, grid.to, ...)`; that second `grid.to` is a vector, so
all three plasma scratch arrays have shape `(n_time,)`. The first vector
assignment at `src/Nonlinear.jl`'s `PlasmaVector!`
(`Plas.phase = fraction * e_ratio * E`) therefore attempts to broadcast an
`(n_time, 2)` result into an `(n_time,)` destination and throws
`DimensionMismatch`. Cubature only catches and rethrows the callback exception,
which is why the original stack trace appeared to implicate
`TransModal(...; full=true)`.

The controls rule out the original diagnosis:

- the existing `test_native_modal_npol2.jl` exercises both `full=false` and
  `full=true` with Kerr-only responses and passes the Julia oracle;
- `test_vectorplasma.jl` already constructs the vector response correctly with
  an `(n_time, 2)` example field and passes;
- the failing example reproduces before the first RK step, at the first plasma
  response evaluation, regardless of fibre length.

**Implementation:**

1. Change
   `examples/low_level_interface/full_modal/basic_modal_full_bothpolarisations.jl`
   to pass an `(length(grid.to), 2)` example field to `PlasmaCumtrapz`.
2. Add an explicit compatibility check in `PlasmaCumtrapz`'s callable method
   before routing to `PlasmaVector!`. A vector plasma call whose stored `P`
   shape does not equal the incoming field shape must throw a focused
   `DimensionMismatch` explaining that the constructor's example field must
   have the same polarisation shape. Preserve the intentional scalar and
   `(n_time, 1)` compatibility path.
3. Add a regression test that (a) verifies the focused diagnostic for the
   former mis-construction and (b) evaluates a correctly shaped,
   two-polarisation, `full=true`, Kerr+plasma `TransModal` RHS and proves the
   plasma term is nonzero. This is a Julia-path correctness/robustness test,
   not a native-equivalence item: modal plasma remains intentionally
   `NativeIneligible`.

### 7.2 macOS physics `SIGBUS` in `test_rk45.jl`

The failing call is the plain Julia `RK45.solve`, using in-place
`FFTW.plan_fft!`/`plan_ifft!`; no resident-native stepper, FFI symbol, or Rust
code is involved. On 2026-07-26 it failed twice and passed once at the same
call site. The failing logs reported loading Amalthea's FFTW wisdom from the
package scratchspace immediately before the crash.

`julia-actions/cache@v3` caches `scratchspaces` by default and its key includes
the matrix values and runner OS, but not the concrete macOS CPU model. FFTW
wisdom can encode CPU-specific plan choices, so replaying that scratch file on
a later `macos-latest` host is unsafe even when both runners use the same
architecture label.

**Mitigation:** keep the Julia package/artifact/compiled caches, but set the
action's supported `cache-scratchspaces` input to `false` for the
`macos-latest` physics matrix entry. Do not disable caches globally and do not
change numerical code. Within one job Amalthea may still create and reuse
wisdom generated on that same host; only cross-run restoration is removed.

**Verification:** after pushing the fixed branch, require the full Actions
matrix to pass, then rerun the macOS physics job at least twice on the same
commit. Three consecutive green macOS physics executions, after the previous
2-of-3 failure rate, are the acceptance signal. This is a CI-host mitigation:
if `SIGBUS` recurs with scratchspace restore disabled, reopen the investigation
at in-place FFT alignment or prior memory corruption rather than widening a
test tolerance or touching the native port.

#### First mitigation result and second bounded experiment

The first branch run (`30291822719`, job `90063141471`) disproved
cross-run scratch restoration as a sufficient explanation. The action did not
restore scratchspaces, the job created its own host-local wisdom, and the same
plain-Julia solve still received `SIGBUS` at 94.68% / 20,541 steps. This moves
the evidence toward FFTW's macOS thread pool rather than the wisdom file
itself: CI sets `JULIA_NUM_THREADS=auto`, `Utils.FFTWthreads()` chooses four
FFTW threads per Julia thread (12 on that runner), and this test repeatedly
executes tiny 1024-point in-place plans. The test harness already pins FFTW to
one thread on Windows because that platform's FFTW thread pool crashes under
the same many-Julia-threads setup.

**Second mitigation:** extend that test-harness-only FFTW pin to macOS with
`set_fftw_threads(1)`. Keep Julia threads enabled, so threaded Julia/native
coverage is not removed; keep the scratchspace-cache exclusion as
defence-in-depth against CPU-specific wisdom. Do not change production
defaults or the RK45/FFTW test math. Validate with a fresh full matrix and,
if its macOS physics job passes, two same-commit job reruns. If this still
signals, the remaining experiment is to make `test_rk45.jl`'s two plans
explicitly `FFTW.UNALIGNED`; FFTW.jl already checks new-array alignment before
execution, so that is lower probability than the platform thread pool.

**Result: accepted and closed.** Run `30293434654` passed all 16 matrix jobs.
The macOS physics job passed three consecutive executions on the exact
`3c3eadf` commit: jobs `90068647392`, `90074181421`, and `90075895290`
(6m07s, 6m06s, and 6m25s). The prior branch had failed despite fresh wisdom,
so the evidence supports the macOS FFTW thread pool/oversubscription as the
operative factor. The `FFTW.UNALIGNED` experiment remains only a reopen path,
not current work.

## 8. GPU adaptive acceptance and PPT cumulative scans (2026-07-27)

This plan covers two bounded changes on the isolated
`gpu-adaptive-error-and-expansion` branch. It does **not** widen GPU physics
eligibility: mode-averaged RealGrid Kerr plus optional PPT plasma remains the
whole supported CUDA scope. Raman, ADK, radial, modal, free-space,
z-dependent linops, and shot noise continue to return `NativeIneligible` and
use `CpuNativeSim`.

Standing GPU CI is still the preferred long-term guard. Until it exists, both
changes below require a recorded manual run on the repository's RTX 5060 Ti,
in addition to CPU-only build and regression gates.

### 8.1 Correct pre-acceptance trial state for the GPU weak norm

**Defects.** `CudaNativeSim::step` currently computes the embedded error vector
correctly, but calls `weaknorm_elem_kernel(yerr, field, field, ...)`.
`CpuNativeSim::step` instead forms the fifth-order interaction-picture trial
state

```
y5 = field + dt * Σᵢ DP_B5[i] * kᵢ
```

before calling `weaknorm_c64(yerr, field, y5, ...)`. The GPU only forms `y5`
after `stepcontrol_pi` says the step was accepted, in place on `field_d`.
Consequently, the GPU's tolerance denominator is wrong and adaptive rejection
is unproven.

Source tracing found a second discrepancy in the same block:
`weaknorm_elem_kernel` computes

```
sqrt(mean(abs2(yerr[i]) / (atol + rtol*max(abs(y0[i]),abs(y1[i])))^2))
```

which is Julia's `normnorm`-style elementwise weighting, not the actual
`weaknorm` selected by `RustNativeStepper`. The CPU/Julia oracle computes

```
sy    = Σ abs2(y0[i])
syn   = Σ abs2(y1[i])
syerr = Σ abs2(yerr[i])
errwt = max(sqrt(sy), sqrt(syn), atol)
err   = sqrt(syerr) / rtol / errwt.
```

Correcting only the trial pointer would therefore still leave the adaptive
controller on a different norm.

**Design.**

1. Reuse `ystage_d` as the pre-acceptance trial buffer after all seven stages
   have been evaluated; no additional VRAM allocation is needed.
2. Seed `ystage_d` from `field_d`. When `locextrap != 0`, launch the existing
   `rk45_accumulate_stage_kernel` with `DP_B5` so it writes
   `field + dt·Σ B5ᵢkᵢ` into `ystage_d`. With `locextrap == 0`, the copied
   field is the trial, matching `CpuNativeSim`.
3. Replace the elementwise-tolerance kernel with a kernel that emits the
   three squared-magnitude arrays for `yerr`, `field_d`, and `ystage_d`.
   Replace the existing reduction kernel's **maximum** operation with a
   deterministic sum (the old kernel was not suitable for either the prior
   RMS expression or the real global weak norm), reduce all three arrays,
   then assemble the exact `weaknorm_c64` formula on the host. Allocate two
   additional `n`-double arrays for the old/trial magnitudes and resize the
   reduction scratch to `n` doubles so each reduction can alternate between
   its source array and scratch safely at arbitrary `n` (the old fixed
   1024-double scratch could alias input/output on deeper reductions).
4. Run `stepcontrol_pi` without mutating `field_d`.
5. On acceptance, apply the final interaction-picture propagator to
   `ystage_d`, then swap `field_d` and `ystage_d`. On rejection, leave
   `field_d` untouched and discard the trial. This makes rejection
   transactional and removes the old post-acceptance in-place accumulation.
6. Preserve deferred FSAL behavior: `ks_d[6]` remains the accepted interval's
   final stage, and the existing next-call carry still happens only when
   `t_new > t_old`.

Swapping is preferred to a device-to-device copy after acceptance: both
buffers have identical size and ownership, and the rejected path performs no
state restoration. Julia's host-visible `yn` is copied from `field_d` only
after that decision, as today.

**Acceptance tests.**

- On real CUDA hardware, construct equivalent GPU and CPU/Julia steppers with
  adaptive bounds (`min_dt < max_dt`).
- Force at least one rejected trial. Assert the GPU reports rejection, its
  resident/host field is unchanged, and its `err`/next-`dt` agree with the
  CPU-native or Julia oracle within a tolerance justified by the GPU
  reduction order.
- Retry with the returned `dt` and require acceptance plus close state/error
  agreement.
- Run a genuinely adaptive multi-step Kerr and Kerr+PPT trajectory; require
  CPU/Julia agreement at the normal full-solve tier and independently assert
  that the nonlinear/PPT controls change the oracle by more than that tier.
- Retain the existing fixed-step non-vacuous stage and full-solve checks.

### 8.2 Replace the three single-thread PPT cumulative kernels

**Why this is the first scope-adjacent GPU item.** The existing PPT backend is
20-30× slower than CPU across the measured size range because
`plasma_fraction_kernel`, `plasma_current_kernel`, and
`plasma_polarization_kernel` each scan all `n_time_over` samples on one GPU
thread. This is already the dominant documented GPU performance defect and
would become worse before any radial expansion. Fixing it improves supported
physics without adding a new physical model or eligibility branch.

Each cumulative operation is a trapezoidal prefix sum. Define

```
q[0] = 0
q[i] = 0.5 * (x[i-1] + x[i]) * dt,  i > 0
prefix[i] = Σⱼ₌₀ⁱ q[j].
```

The three consumers then apply, respectively:

```
fraction[i] = preionfrac + 1 - exp(-prefix_rate[i])
current[i]  = prefix_phase[i] + ionpot*rate[i]*(1-fraction[i])/eto[i]
pto[i]     += density * prefix_current[i].
```

**Design.**

1. Add a work-efficient Blelloch scan kernel over fixed 256-element blocks.
   Each block loads its trapezoidal increments into shared memory, performs
   an exclusive upsweep/downsweep, writes the local inclusive prefix, and
   records one block total.
2. Scan the much smaller block-total array in order with one device thread.
   This leaves at most `ceil(n_time_over/256)` serial additions (513 at the
   largest previously benchmarked 131,073-sample grid) rather than
   `n_time_over` serial nonlinear operations.
3. Add parallel finalizer kernels that add the preceding-block offset and
   perform the fraction transform, loss-current term, or polarization
   accumulation.
4. Allocate one reusable `plas_scan_sums_d` buffer at
   `ceil(n_time_over/256)` doubles. Reuse existing plasma arrays for the
   local-prefix outputs: fraction in `plas_fraction_d`, current in
   `plas_current_d`, and polarization scratch in `plas_phase_d` after phase
   has been consumed.
5. Keep the scan launch order deterministic. A parallel prefix necessarily
   changes floating-point association from the CPU's left-to-right
   `cumtrapz!`; this is a documented method/reassociation difference, not a
   reason to loosen the end-to-end test beyond the tightest measured safe
   tier.

This two-level design is intentionally simpler than recursive arbitrary-depth
scan machinery. It covers the current one-dimensional mode-averaged buffers;
radial support would need a segmented/batched extension and remains out of
scope.

**Acceptance tests and performance gate.**

- Existing Kerr+PPT fixed-step GPU-vs-Julia equivalence remains non-vacuous
  and green. Record the new measured tolerance; do not preserve the current
  `1e-12` assertion blindly if the justified parallel-reassociation floor is
  slightly higher.
- Add or extend a direct small-size case that crosses block boundaries
  (including a partial final block) so block offsets cannot be omitted while
  the full-solve test still passes by weak physics.
- Benchmark the supported Kerr+PPT `native_step` path on real hardware before
  and after at representative `n_time_over` sizes. Keep the change only if it
  is a genuine improvement at production-shaped sizes; otherwise revert the
  scan implementation and retain this record as a negative result.
- `cargo test`, the focused CUDA Julia tests on hardware, and the full
  `LUNA_TEST_GROUP=rust` regression group must pass.

**Measured result and dispatch decision (RTX 5060 Ti, driver 610.43.02).**
Identical fixed-step Kerr+PPT benchmark, minimum of three five-step batches
after one warmup step:

| `length(Eω)` | `n_time_over` | old GPU ms/step | parallel GPU ms/step | CPU ms/step | new GPU/CPU |
|---:|---:|---:|---:|---:|---:|
| 2,049 | 8,192  | 75.82  | 1.520 | 1.245 | 0.82× |
| 4,097 | 16,384 | 153.92 | 2.121 | 2.289 | 1.08× |
| 8,193 | 32,768 | 321.02 | 1.559 | 4.584 | 2.94× |

The parallel implementation clears the keep/revert gate by roughly 50-206×
against the old GPU path. It also invalidates the old dispatch premise that
PPT has no crossover. Add `_GPU_PPT_N_THRESHOLD = 8192` in `RK45.jl` and let
`:auto` select supported PPT configs at or above it. This deliberately leaves
margin above the marginal n=4,097 result and selects the first measured point
with a substantial win (n=8,193). The
`AMALTHEA_USE_RUST_CUDA_NATIVE=1` master opt-in remains mandatory, and `:off`
and `:on` retain their existing meanings. Extend the pure dispatch test with
small/large PPT cases so this policy remains hardware-independent and
explicit.

## 9. 2026-07-28 confirmed-bug repair plan

This section records the implementation design for the concrete defects found
by the post-release review. The fixes are intentionally narrow: repair the
observed behavior, add a regression that fails on the old implementation, and
avoid broadening native/GPU physics support while doing so.

### 9.1 Preserve source indices in `RangeExec`

`runscan(::Scan{RangeExec})` currently enumerates the selected slice, so a
request for `3:4` reports scan indices `1:2`. Iterate the requested indices
directly and index the flattened Cartesian-product array with each original
index. Existing bounds behavior is retained. Add a non-one-based range
regression that checks both the reported index and selected values.

### 9.2 Make native-point output conditions single-shot

Both output handlers repeatedly evaluate every true save condition in a
`while` loop. That loop is required only for `GridCondition`, whose returned
time advances through a prescribed grid and may need to catch up several
samples in one solver callback. Native-point predicates such as `always`,
`every_nth`, and user functions describe whether the current accepted point
is saved; reevaluating them without advancing the solver state either loops
forever or mutates their counters multiple times.

Introduce internal condition dispatch that stops the two built-in native-point
conditions after one save. `every_nth` becomes a callable state object so the
handler can identify it without changing its public constructor. Preserve the
historical repeated-evaluation contract for unknown/custom conditions, and
retain `GridCondition` catch-up. Apply the same rule to `MemoryOutput` and
`HDF5Output`. Regressions must cover terminating `always`, the expected cadence
of `every_nth`, and multi-sample catch-up for `GridCondition`.

### 9.3 Correct analytic-signal and real-oversampling edge bins

Use one shared analytic-signal mask for direct and planned Hilbert transforms.
For even lengths, keep DC and Nyquist unchanged, double only bins
`2:N/2`, and zero bins after Nyquist. For odd lengths, keep DC, double bins
`2:(N+1)/2`, and zero the remaining negative-frequency bins. Explicit bounds
guards cover the degenerate short arrays.

For real FFT zero-padding, an even-length input's Nyquist coefficient becomes
an ordinary positive-frequency coefficient in the longer transform. Halve
that copied edge coefficient after applying the length scale so the inverse
real transform does not double a pure-Nyquist signal. Odd-length input has no
standalone Nyquist coefficient and needs no adjustment. Add even- and
odd-length highest-bin Hilbert regressions plus an even-Nyquist oversampling
round-trip regression.

### 9.4 Forward `shape` through `Tools.getN`

`getN(...; shape=...)` currently hard-codes `:sech` when computing the
dispersion length. Pass the caller's shape through to `Ld`. Test `:sech` and
`:gauss` against the defining formula and verify that `Lfiss`, which delegates
to `getN`, inherits the correction.

### 9.5 Harden CUDA field-transfer FFI contracts

Mirror the CPU-native validation in the CUDA implementation before creating
Rust slices: reject null pointers, mismatched lengths, and invalid stage
indices. Replace transfer-path `unwrap`/size assertions with returned errors
so malformed FFI input produces `-1` rather than a Rust panic across the ABI.
Add hardware-gated Rust regressions for each rejected argument class and keep
the valid transfer round trip covered.

### 9.6 Make required-CUDA test runs fail instead of skip

Add the opt-in test-only contract
`AMALTHEA_REQUIRE_CUDA_TESTS=1`. With it set, CUDA initialization or
availability failures in the Julia and Rust GPU test suites are test failures;
without it, developer machines without usable CUDA retain the existing skip
behavior. This provides a strict mode for a future standing GPU runner without
changing normal CPU-only test execution.

### 9.7 Replace stale dense-output GPU skip with measured coverage

The GPU stage path is now implemented, so the old unconditional skip no longer
documents the real limitation. The CUDA backend still lacks the two extra
dense-output stages and therefore intentionally uses the existing fourth-order
fallback. Replace the stale skip with a hardware-gated, non-vacuous convergence
test that measures this fallback. Do not claim fifth-order GPU interpolation
until `compute_extra_stages` is implemented and a corresponding order test
passes.

### 9.8 Unify serial and bucketed test discovery

Store the allowed test roots in one plain-text manifest shared by Julia and
Python: `test/` and `amalthea/tests/`. Serial discovery continues to use
`@run_package_tests` but filters every discovered item to those exact roots;
the Python sharder scans the same roots and passes checkout-relative file
identities to the bucket runner. Keep historical timing keys as basenames for
files directly under `test/`, while using repository-relative names for the
secondary root so existing timing data remains useful and cross-root filename
collisions cannot alias.

Add a Rust-tagged meta-test that independently enumerates tagged files under
the shared roots and compares that set with the Python discovery command's
machine-readable listing. Make the maintained `examples` group part of
`run_full_gate.py`'s default schedule: a command named “full gate” should not
silently omit an active CI group. This changes the documented default from
seven to eight groups rather than renaming the gate.

## 10. 2026-07-28 coverage and test-balancing follow-up

### 10.1 One maintained group manifest and complete assignment guard

Add `test/test_groups.txt` as the canonical eight-group list. The local full
gate reads it instead of hard-coding a second copy. Extend
`test_test_manifest.jl` to enumerate every syntactically valid `@testitem`
declaration under `test/test_roots.txt`, assert that each item has at least one
maintained group tag, compare Julia's independently enumerated identities with
Python discovery for every group, and verify that every maintained group
appears in `.github/workflows/run_tests.yml`. Standalone scripts such as
`benchmark_native_default.jl` contain no executable `@testitem` declaration
and remain covered by their dedicated jobs.

The meta-test also requires a timing entry (exact item identity or documented
file fallback) for every scheduled item. New tests can no longer silently
degrade balancing until somebody notices a straggler.

### 10.2 Schedule test items, not only files

Extend `parallel_group_tests.py` to discover the repository's standardized
single-line `@testitem "name" tags=[...]` declarations. Use the checkout-
relative file identity plus the test-item name as the scheduling key when a
file contains multiple items; retain the basename identity for single-item
files so existing timing history remains useful. `run_group_bucket.jl`
filters on both exact path and item name.

If an item-specific timing is absent, divide the legacy whole-file timing
among that file's items rather than charging the full duration to each.
Timing-log filenames must be generated from a sanitized stem plus a stable
digest so secondary-root paths and item names cannot create directories or
collide. Keep `--list-files` for compatibility and add machine-readable
`--list-items`/bin-listing output for coverage tests and CI diagnostics.

Split the single 500-line `Interface` test item into independent items at its
existing top-level testset boundaries. Do not change assertions or physics;
the purpose is to expose units that the item-level scheduler can balance.

### 10.3 Reuse the bounded LPT runner in GitHub Actions

Replace the workflow's serial `julia-runtest` step with
`parallel_group_tests.py` for the same group. Use two worker processes for
Linux and Windows jobs with more than one item, one worker for examples, and
one worker for both macOS jobs. Keeping macOS serial preserves the
BACKLOG-item-11 SIGBUS mitigation; the warning about the runner's unused
`aws/tap` is harmless and should not be “fixed” by trusting the tap or
disabling Homebrew security.

Each bucket sets Julia, OpenBLAS, and OMP thread counts from one CPU budget so
concurrent processes do not multiply `JULIA_NUM_THREADS=auto` across the
runner. Mirror `runtests.jl`'s Windows/macOS `set_fftw_threads(1)` and Windows
HDF5-locking setup in `run_group_bucket.jl`.

The replaced `julia-actions/julia-runtest` invocation also supplied
`--check-bounds=yes`, `--depwarn=yes`, `--compiled-modules=yes`,
`--inline=yes`, and user-code coverage. Preserve those semantics behind an
explicit scheduler `--ci` mode instead of silently weakening the hosted gate.
Give each worker its own LCOV trace file beside its log so parallel buckets
cannot race while writing coverage. Local timing and full-gate runs retain
their existing lower-overhead command unless `--ci` is requested.

### 10.4 Verification

Before changing expected CI wall time:

1. unit-test discovery, legacy timing fallback, exact item filtering, safe log
   names, CI command flags, and LPT bin balance without launching Julia;
2. refresh timings for every maintained group on an otherwise-idle machine;
3. run the split interface group and manifest meta-test through the bucket
   runner, proving no duplicate or omitted assertions;
4. run representative two-worker Rust/physics groups locally and compare
   counts with serial baselines;
5. validate workflow YAML and inspect printed CI bins. The first pushed run,
   not local estimates, supplies the authoritative hosted-runner improvement.

### 10.5 Hosted Windows encoding follow-up (2026-07-29)

The first pushed matrix reached the new scheduler on both Windows jobs but
failed before test execution: Python 3.12 used the host's CP-1252 default for
`Path.read_text()`, while the maintained Julia test files are UTF-8 and contain
Unicode math identifiers. Discovery raised `UnicodeDecodeError` on byte
`0x81` in both the physics and Rust jobs.

Make UTF-8 part of the scheduler's explicit file-format contract rather than
depending on the process locale. Pass `encoding="utf-8"` for maintained
manifests, source declarations, timing files, and group lists; parse Julia
worker logs as UTF-8 with replacement for a malformed diagnostic byte so log
decoding can never hide the underlying test result. Keep child stdout pointed
at the existing log files unchanged. Add a unit assertion that declaration
discovery requests UTF-8 explicitly, rerun the local scheduler/meta/full gates,
then push and require both Windows jobs to pass on the new hosted run.

The UTF-8 patch's first hosted run proved discovery on Windows: physics passed
and Rust launched both Julia buckets. The second Rust bucket later failed with
112 non-passing assertions, but the scheduler printed only its aggregate
summary and runner-local log path; Actions discarded that file when the job
ended. Before changing any assertion or platform behavior, make a failed
bucket's complete UTF-8-decoded worker log part of scheduler stdout, delimited
with stable begin/end markers. Test this diagnostic without launching Julia.
The worker logs are compact TestItemRunner output (kilobytes, not raw assertion
streams), so emitting the complete file preserves the first error and stack
trace without risking the ambiguity of a tail-only excerpt. Use the next
hosted Windows Rust result to identify and then fix the platform-specific
failure; the numerical deficit alone is not sufficient evidence for a code
change.

The first diagnostic run reached the begin marker but exposed another Windows
locale boundary: Python decoded the worker file as UTF-8, then CP-1252
`sys.stdout` rejected TestItemRunner's `✓` character before any test detail was
emitted. Render diagnostic content through the active stdout encoding with
`backslashreplace` first. Representable text remains unchanged and unsupported
characters become lossless `\u`/`\U` escapes, so emitting a diagnostic can
never replace the underlying test failure with a console-encoding exception.
Cover this specifically with a CP-1252 output-safety unit test before the next
push.

The console-safe trace then identified the original test failure precisely.
Python's Windows text stdout writes CRLF; the Julia manifest meta-test used
`split(..., '\n')`, leaving `\r` on every non-final scheduled identity. Hosted
assertions showed values such as `"test_grid.jl\r"` compared with
`"test_grid.jl"`, causing discovery and timing checks to fail across every
maintained group. Parse Python subprocess output with
`readlines(IOBuffer(output))` for the same platform-independent newline
handling already used for repository manifests. Add an explicit synthetic
CRLF assertion to the meta-test and use the helper for both group discovery
and the final secondary-root Rust membership check. No scheduler output format
or test membership changes.

### 10.6 Preserve live CI visibility under parallel buckets

Redirecting each Julia worker to a private log prevents interleaved output, but
the current `as_completed` loop produces no durable Actions output until every
worker exits. GitHub can therefore say only that the step is in progress; a
reviewer cannot distinguish a healthy long test from a hung process or see
which tests a bucket owns.

Keep the non-interleaved worker logs and existing bucket granularity. In CI
mode, print each worker's complete assigned item list before launch and flush
it immediately. While futures remain active, run a reporter that wakes once
per minute and prints, with flushing, each active worker's elapsed wall time,
current log byte count, and most recent non-empty log line (console-safe and
length-bounded). Report process completion as soon as its future resolves;
retain the existing final parsed summaries and complete failed-log emission.
Test activity extraction and formatting without launching Julia. This restores
live evidence without serializing items, duplicating worker output, or claiming
an exact current test when TestItemRunner has not emitted such an event.

## 11. 2026-07-31 correctness, safety, CI, and GPU campaign

**Status: complete 2026-07-31.** The four work units below were implemented,
independently reviewed, and recorded in the appended `PORT_LOG.md` entries.
No standing GPU runner was added: CUDA validation remains local to the RTX
5060 Ti until the lead reopens that deliberately deferred item.

### 11.1 Make `norm=` and `locextrap=false` truthful on every stepper — complete

At campaign start both Rust steppers hard-coded `weaknorm_c64`, even though
`solve_precon` forwarded an arbitrary `norm` keyword. Native eligibility is
therefore restricted to `norm === weaknorm`: `RustNativeStepper` and
`RustPreconStepper` constructors reject any other function with
`NativeIneligible`, while `solve_precon` routes such calls directly to
`PreconStepper` even when either Rust toggle is enabled. Do not add a norm enum
or callback ABI in this repair; Julia remains the complete arbitrary-function
fallback. A regression must use a state where `maxnorm` accepts near
`err=0.897` while `weaknorm` rejects near `err=1.181`, proving the fallback is
behavioral rather than a type-only assertion.

**Superseded by §17 (2026-08-26).** This campaign had the DOPRI weight names
reversed: the final Butcher row is the propagated fifth-order solution, while
the `5179/57600, …, 1/40` vector is the embedded fourth-order estimate. A
post-RHS stage is not a solution in either mode. Every backend now explicitly
forms `b5` for `locextrap=true` and `b4` for `locextrap=false`; the error is
`b4 - b5`. The earlier stage-preservation description is historical only and
must not be copied into new code.

Tests cover direct legacy/resident constructors, `solve_precon` dispatch,
accepted and rejected steps, one-step equivalence, and a fixed-step multi-step
trajectory. `locextrap=false` targets the reassociation tier (approximately
`1e-13`) on legacy and CPU resident paths and must also pass the strict real-
CUDA suite; `locextrap=true` is retained as a regression control.

**Result:** `src/RK45.jl` now routes every non-`weaknorm` request to the Julia
oracle and rejects direct Rust construction. The focused CPU suite passed
**61/61**: the deliberately discriminating case accepted under `maxnorm` at
about **0.896706** and rejected under `weaknorm` at about **1.18067**; the
`locextrap` candidates differ by about **3.9694e-5**, so the check cannot pass
if the flag is ignored. The independent correctness review approved the
fallback and final-stage semantics.

### 11.2 Harden the resident FFI boundary and CUDA setup transaction — complete

`native_step`'s documented return codes become real: validate `sim`, `yn`, and
`result` before dereference, run the backend call inside
`catch_unwind(AssertUnwindSafe(...))`, return `-1` for invalid pointers and
`-2` for a contained panic, and never let an unwind cross `extern "C"`.
Backend `step` implementations retain their normal `0`/error returns.

Correct `native_set_mode_avg_params`'s length contract. `towin` is
`n_time_over` elements; `owin`, `sidx`, `pre_re`, `pre_im`, and `beta` are
the resident spectral state length `sim.n`. Before constructing any slice or
allocating, require positive dimensions, `n_time_over >= n_time`, and a state
shape consistent with the configured grid (`sim.n == n_time/2 + 1` for
RealGrid, `sim.n == n_time` for EnvGrid). The CPU backend must also confirm
that FFT plans were configured for those same dimensions. Optional null
arrays keep their documented identity/default behavior; a half-present
`pre_re`/`pre_im` pair is rejected rather than silently defaulted.

CUDA mode-averaged setup becomes transactional. Compute byte counts with
checked multiplication and checked `usize`→`i32` conversion; build host
vectors, all device buffers/copies, and both new cuFFT plans in temporaries.
Only after every operation succeeds are old fields/plans replaced; then destroy
the superseded plans. On a second-plan failure destroy the first temporary.
Allocation/copy/plan errors return a nonzero code and leave the prior usable
configuration untouched. Factor staging behind a small internal helper whose
test implementation can inject allocation, copy, and second-plan failures;
assert the previous field/config still round-trips after each failure.
Null-pointer, dimension, panic-containment, and real-CUDA valid/invalid lifecycle
tests join the existing FFI safety net.

**Result:** `native_step` now contains unwinds and the mode-averaged setters
validate before dereferencing. `CudaNativeSim` retains a usable old setup when
strict real-CUDA staging fails. The focused native FFI suite passed **28/28**;
the final strict Rust gate passed **79 library + 3 build-policy = 82/82** in
normal and `-D warnings` builds with `AMALTHEA_REQUIRE_CUDA_TESTS=1`.

### 11.3 Clean CI warnings, enforce real PTX in strict mode, and validate CUDA locally — complete

Project-owned warnings are fixed narrowly: `SHA` compatibility becomes
`"0.7, 1"`; the two local `sumfunc` definitions in `test_maths.jl` receive
distinct names; and the PPT cache docstring renders `$HOME` literally without
Documenter treating it as interpolation. The macOS `aws/tap` annotations,
Node `punycode` notices, and ordinary CPU-build dummy-PTX warning are recorded
as hosted/upstream or expected noise, not silenced by weakening security.

`amalthea/build.rs` watches `AMALTHEA_REQUIRE_CUDA_TESTS`. In ordinary builds,
missing/failing `nvcc` still emits dummy PTX so CPU-only development works. In
required-CUDA mode, missing `nvcc`, failed compilation, or absent/non-real PTX
fails the Cargo build before any self-skipping test can run. Add a build-script
unit/integration seam that verifies both ordinary fallback and strict failure.

Set workflow permissions to `contents: read` by default. Grant `contents:
write` only to TagBot, the release `publish` job, the documentation deployment
job, and the main-branch benchmark publisher; grant `issues: write` only to
the upstream-sync issue job. Test, release-build, and PR-only jobs remain
read-only. Report the repository's current lack of branch protection without
changing repository settings.

Restore local CUDA before physics expansion. Use
`/usr/local/cuda-13.3/bin` explicitly, then (with user-approved privilege)
run `nvidia-modprobe` to recreate `/dev/nvidia*`; if the driver still cannot
communicate, inspect device permissions, persistence service, and kernel state
before proposing reinstall/reboot. With no source change to the backend,
establish: strict `cargo test`, a release build containing real PTX, the focused
CUDA+dense/dispatch suite (prior baseline 104/104), and the strict balanced Rust
group. Record exact commands and results; do not register this machine as a
self-hosted runner.

**Result:** project-owned `sumfunc`, Documenter `$HOME`, SHA-compatibility,
and expected-dummy-PTX warnings were addressed without suppressing hosted or
upstream notices. Test, release-build, documentation, and upstream-sync
permissions now follow least privilege. The RTX 5060 Ti (driver **610.43.02**)
produced real PTX markers in strict mode. Audited hosted evidence is test run
**30642534593 (16/16)** and documentation run **30642537095 (success)**; no
post-diff remote run was triggered, branch protection remains absent, and the
repository default workflow permission remains write because repository
settings were deliberately not changed.

### 11.4 First GPU expansion: mode-averaged RealGrid ADK — complete and retained

After the unchanged-backend hardware baseline became green, the implementation
extended only the existing constant-linop, scalar-density, mode-averaged
RealGrid path. It adds an
`adk_ionization_kernel` reproducing `AdkIonizationRate::rate` from the seven
transferred constants: absolute field, exact zero for non-finite or
below-threshold input, the current power/exponential expression, and the
`avfac != 1` cycle-average multiplier. `CudaNativeSim::set_plasma_params_adk`
validates the handle and stores those scalars; a rate-kind flag selects ADK or
the existing PPT LUT kernel. The downstream parallel fraction/current/
polarization scans and finalizers are reused unchanged. No Julia FFI signature
changes.

GPU eligibility broadens only to exactly one plain Kerr response plus at most
one **thresholded** ADK `PlasmaCumtrapz`, still excluding Raman, shot noise, mixtures,
z-dependence, and radial/modal/free-space geometries. Direct kernel tests cover
NaN/infinities, both signs, threshold boundaries, cycle averaging, and CPU
`AdkIonizationRate` equivalence. Integration coverage requires comparable
nonzero CPU/GPU stage derivatives; an ADK-on/off Julia effect at least 100×
the asserted tolerance; fixed-step GPU/CPU/Julia agreement; deliberate
reject/retry with bit-exact rejected state; and an adaptive trajectory.

Measure the production-shaped ADK case at `length(Eω)=8193`
(`n_time_over=32768`) using the same warmup and minimum-of-three five-step
batches as the PPT threshold study. Retain the CUDA ADK source and production
eligibility only if GPU is at least 1.4× faster than CPU with margin; choose
the first measured size meeting that bar as a separate ADK threshold. If the
bar is not met, revert the CUDA ADK implementation and eligibility changes,
retain only the benchmark/correctness evidence in the design and PORT_LOG, and
record the measured no-go. Do not leave a forced-on production path or guess
an automatic threshold. Raman and all new geometries remain deferred.

**Result:** the pointwise ADK kernel, ADK parameter storage, and narrow
eligibility landed without a Julia FFI signature change. Independent math and
code reviews approved the formula/path. Direct strict-CUDA coverage plus the
Julia ADK integration suite (**17/17**, including non-vacuity, stage, fixed,
adaptive, and reject/retry checks) passed; the existing focused CUDA suite
passed **101/101**. At `length(Eω)=8193`, `n_time_over=32768`, warmup plus the
minimum of three five-step batches measured CPU **[3.726, 3.707, 3.683]**
ms/step and GPU **[2.433, 1.965, 1.716]** ms/step: **2.147×**, clearing the
`>=1.4×` gate. Production `:auto` therefore retains the exact
`_GPU_ADK_N_THRESHOLD = 8193`; `threshold=false` stays CPU fallback rather
than selecting the CUDA ADK kernel.

## 12. GPU mode-averaged SDO Raman

Status: **Complete 2026-08-02.** This was the first broader S3 expansion after the
strict CUDA baseline and thresholded ADK slice. It is deliberately split into
two ordered subphases because `CudaNativeSim` currently owns only the RealGrid
r2c/c2r plans; EnvGrid needs a c2c setup without changing the public FFI.

### 12.1 Scope and eligibility

Support exactly the constant-linop, scalar-density, mode-averaged combinations
already accepted by the CUDA backend, with one plain Kerr response and at most
one `CombinedRamanResponse` flattened by
`Raman.flatten_sdo_oscillators`. The resident CUDA ADE capacity is **1–64
flattened oscillators**; N₂ rotation produces 49 and rotation+vibration 50,
while larger responses remain CPU fallback. This includes single damped
oscillators and flattened rotational non-rigid responses. RealGrid uses `RamanPolarField` with
both `thg=true` and `thg=false`; EnvGrid uses `RamanPolarEnv` and has no THG
branch. Keep `:SiO2` intermediate broadening, mixtures, shot noise,
z-dependent Raman, and radial/modal/free-space combinations explicitly
ineligible and on the CPU fallback.

### 12.2 RealGrid implementation

Extend `CudaNativeSim` with resident device storage for the oscillator
`PrecomputedStepCoeffs`, intensity, and Raman polarization. Upload the same
coefficients computed by `raman.rs::PrecomputedStepCoeffs::compute` through the
existing `native_set_raman_params` call; do not duplicate the coefficient
formula in Julia or alter the FFI signature. Reuse `raman_ade_kernel` with a
resident launch over the oversampled mode-averaged time grid. For `thg=true`,
compute `E²` pointwise. For `thg=false`, add a resident c2c Hilbert plan and
apply the exact `RamanPolarField` analytic-signal bin convention before the
ADE launch. Accumulate `pto += density * eto * raman_p` before the shared
windowing and spectral normalization.

The CUDA path must not allocate/copy a temporary Raman solver per RK stage.
The existing CPU `TimeDomainRamanSolver::solve_gpu` may remain as a separate
legacy fallback, but its per-call allocation behavior must not be reused by
the resident stepper.

### 12.3 EnvGrid implementation

Extend mode-averaged CUDA setup with c2c normal and oversampled plans and
complex time/frequency buffers, preserving the current RealGrid setup and
transactional replacement behavior. Compute the envelope intensity as
`0.5*abs2(E)` in a real device buffer, run the same real ADE recurrence, and
accumulate `pto += E * (density * raman_p)`. The existing EnvGrid Kerr kernel,
RK buffers, error path, and frequency normalization remain unchanged.

### 12.4 Julia wiring and dispatch

Broaden `_gpu_native_eligible` only for the two scopes above. The existing
`native_set_raman_params` FFI symbol is sufficient; CUDA setup failure must
return a nonzero code and cause `NativeIneligible`, never silently omit Raman.
Keep `AMALTHEA_USE_RUST_CUDA_NATIVE=1` as the master opt-in and use
`AMALTHEA_NATIVE_GPU=on` in raw correctness tests. Plan 05 measured the
production-shaped CPU/GPU classes but reached at most `1.141x`, below the
repository's established `1.4x` retention bar; each named Raman policy
threshold therefore remains unset and `:auto` remains CPU for Raman.

### 12.5 Acceptance and tests

`test/test_native_cuda_raman.jl` adds strict-CUDA-gated RealGrid and EnvGrid
items with direct CPU-ADE/device stage comparisons, Julia Raman-on versus
Raman-off controls, fixed-step full-solve equivalence, and an adaptive
rejected trial whose field is bit-exact before retry. The item passed 53/53 on
the local CUDA 13.3 hardware; RealGrid and EnvGrid GPU-vs-CPU fixed
trajectories measured about `5e-16` and `2e-16`. Fallback coverage proves
`:SiO2` does not select CUDA. The test self-skips without hardware, while
`AMALTHEA_REQUIRE_CUDA_TESTS=1` turns initialization or dispatch failure into
a test failure. `:auto` deliberately remains CPU for Raman after the Plan 05
benchmark no-go; `:on` remains the explicit CUDA route.

The capacity follow-up adds direct N₂ rotation and rotation+vibration
stage/fixed-solve coverage at 49/50 oscillators, hardware-independent dispatch
coverage for counts 64 and 65, and a generated Rust/PTX capacity contract.
The 64-oscillator kernel state is 1024 bytes of `Float64` ADE state per active
thread (`q[64]` plus `dq[64]`), versus 512 bytes at the old 32-oscillator
limit. The real CUDA 13.3 cubin reports a 1024-byte stack frame, 62 registers,
and zero spill stores/loads, so the retained mode-averaged workload is usable.

## 13. Portable installation on ARM64 and CPU-only hosts

Status: **Complete 2026-08-10.** Hosted native ARM64 installation/FFI job
`93298544991` passed in release-candidate run `31334708624`; release workflow
`31383860726` published and checksum-verified the Linux AArch64 binary.
Related tracking: `BACKLOG.md` S6 item 4.

### 13.1 Problem and supported boundary

The native crate is already architecture-safe: x86 AVX2 code is guarded by
`cfg(target_arch = "x86_64")`, AArch64 has its own detection path, and the
resident CPU kernels have scalar/portable implementations. CUDA libraries are
loaded dynamically only after the explicitly opt-in GPU backend is selected.
However, installation does not make those properties dependable:

- releases publish no `aarch64-unknown-linux-gnu` asset, so a Raspberry Pi or
  other 64-bit Linux ARM user must have Cargo even for a tagged release;
- `deps/build.jl` maps every Windows host to x86_64 and every macOS host to
  AArch64 instead of matching both OS and architecture, which can request an
  incompatible binary;
- source builds probe for `nvcc` unconditionally and use a host-specific
  `/usr/local/cuda-13.3` path before conventional CUDA locations;
- the dummy-PTX fallback makes CPU-only builds work, but there is no supported
  user setting for selecting that mode and an accidental later CUDA opt-in
  reports only a low-level PTX load error.

This item makes **64-bit ARM** first-class: Apple Silicon remains supported and
Linux AArch64 gains a release asset. ARMv6/ARMv7, Windows ARM64, Intel macOS,
and non-glibc Linux remain source-build fallbacks rather than being assigned a
binary built for another architecture. They are not claimed as release-tested
platforms by this item.

### 13.2 Build-time CUDA contract

Introduce `AMALTHEA_CUDA_BUILD=off|auto|required`:

- `off` writes the CPU-only PTX marker without looking for or invoking `nvcc`;
- `auto` tries `NVCC`, `CUDA_HOME`/`CUDA_PATH`, `/usr/local/cuda`, and then
  `PATH`, retaining the current developer convenience of falling back to a
  CPU-only library if compilation is unavailable;
- `required` requires `nvcc` and real PTX and fails the build otherwise.

`deps/build.jl` and release binaries default to `off`, so installing Amalthea
never requires a CUDA toolkit. Direct `cargo build` remains `auto` to preserve
the current developer workflow. `AMALTHEA_REQUIRE_CUDA_TESTS=1` remains a
backwards-compatible strict-test override and forces `required` regardless of
the ordinary setting. Invalid values fail with an actionable message rather
than silently selecting a policy.

The runtime CUDA backend remains opt-in through
`AMALTHEA_USE_RUST_CUDA_NATIVE=1`. If that switch reaches a library built with
dummy PTX, initialization must fail before loading CUDA libraries and explain
that the user needs a source rebuild with `AMALTHEA_CUDA_BUILD=required`.

### 13.3 Packaging and CI

`deps/build.jl` will resolve target triples from `(Sys.KERNEL, Sys.ARCH)` and
recognize exactly four release artifacts: Linux x86_64, Linux AArch64, macOS
AArch64, and Windows x86_64. The release workflow adds a native
`ubuntu-22.04-arm` build for `aarch64-unknown-linux-gnu` (the oldest hosted ARM
image, for a broader glibc baseline); all release jobs set
portable `RUSTFLAGS=""` and `AMALTHEA_CUDA_BUILD=off`.

A standing ARM64 portability job must build and test the crate natively with
CUDA disabled, run Julia's package build on that same host, and execute a small
FFI smoke test. Pure installer tests cover every supported and deliberately
unsupported OS/architecture mapping. Rust build-policy tests cover all three
CUDA modes, strict-test precedence, invalid configuration, and the CPU-only PTX
marker. Local x86 validation uses `AMALTHEA_CUDA_BUILD=off` and must not depend
on this workstation's installed CUDA toolkit.

## 14. Public claims and backend comparison benchmark

Status: **Complete 2026-08-11.**

The public README and historical v1.0.0 metadata currently overstate API
compatibility and hardware dispatch, while the benchmark published at the
documentation-site root measures only native step time. Correct the public
surface as one bounded documentation/benchmark unit:

1. Point documentation links at Documenter's `stable/` tree rather than the
   benchmark dashboard at the GitHub Pages root.
2. Describe compatibility as an intention backed by the repository's actual
   cross-platform Julia/native equivalence suites, not as an unconditional
   promise. Preserve upstream Luna.jl authorship while identifying the
   Amalthea.jl maintainer in package metadata.
3. Annotate the v1.0.0 changelog and release notes: `dispatch.rs` was
   detection-only, no Vulkan propagation implementation existed, and the
   package was not registered in Julia General.
4. Add a standalone comparison script for the same fixed physical workload
   through the retained Luna-compatible Julia oracle
   (`AMALTHEA_USE_RUST_NATIVE=0`) and Amalthea's resident CPU backend
   (`AMALTHEA_USE_RUST_NATIVE=1`, GPU forced off). Use a fixed seed, disable
   shot noise, warm both paths, time repeated complete solves, report host and
   Julia metadata, and reject the result unless both output fields agree at
   the established full-solve equivalence tier. This isolates backend cost in
   one checkout; it must be labelled as a backend comparison rather than a
   benchmark against an independently installed current Luna.jl release.

The README will publish a dated result with the exact command, workload,
timing statistic, hardware, version/commit, and numerical error. The existing
CI trend graph remains explicitly described as an internal regression guard,
not evidence of Luna-versus-Amalthea speedup.

The retained five-trial result on Linux x86_64/AMD Zen 3 with Julia 1.12.6
and one Julia/OpenBLAS/OMP thread is intentionally a non-speedup: the Julia
oracle median was 0.985609 s and resident native median 1.113455 s, a
Julia/native ratio of 0.885x, while the final fields agreed to
`1.6624194468057829e-9`. That result replaces the unsupported implication that
native is universally faster and gives users a script to rerun on their own
hardware.

The repository changelog, public GitHub v1.0.0 release, and Zenodo record
`21327636` now carry the historical correction. The owner published the Zenodo
metadata edit, and the public API verified revision 6 on 2026-08-11: the false
General-registry phrase is replaced and the compatibility/dispatch correction
notice is visible without changing the archived files or DOI.

## 15. CPU ownership, QDHT, Raman SIMD, and concurrency optimization

Status: **implemented and locally validated 2026-08-24; Apple-host run pending.** This is the
first production unit following the paused deep-performance audit. It preserves
the frozen portable artifact and every audit result already in the dirty
worktree. CUDA is outside this unit except that shared Raman data must retain
the existing CUDA packing contract.

### 15.1 Evidence and retention gates

The accepted audit evidence gives field-sync Julia/native ratios of `0.45356x`,
`0.68219x`, and `0.85421x` at small/medium/large sizes. Medium radial fixed RHS
and one-step ratios are `0.81405x` and `0.77898x`. A fresh ten-sample,
one-physical-core focused baseline on 2026-08-24 reproduces the one-step
regressions: radial Kerr `0.59489x`, radial mixture `0.80407x`, radial
rotational Raman without THG `0.74683x`, mode-averaged rotational Raman
`0.66487x`, and radial shot noise `0.98595x`. Every cell passed its frozen
correctness gate; Rust-side Julia-visible allocations were 393,784 bytes for
plain radial steps and 787,000 bytes for the larger-scratch branches.

Hardware counters are unavailable on this host even outside the workspace
sandbox (`perf_event_paranoid=4`, no `CAP_PERFMON`). Retention therefore uses
the audit harness's pinned-core randomized timing/allocation protocol, focused
temporary substage timers where necessary, and exact source-level allocation
accounting. Each production optimization must improve an affected complete
step or solve by at least 5%, or remove a measured regression. Physics
tolerances are not widened.

### 15.2 Native-step ownership and synchronization

`RustNativeStepper.step!` will copy the pre-attempt field into its existing
`s.y` start-of-interval buffer before `native_step`, replacing the allocating
`copy(s.yn)`. This is valid for accepted and rejected attempts: `s.y` is the
dense-output left endpoint only after acceptance, while on rejection it may be
overwritten by the same unchanged retry start without observable effect.

The generic solve loop will call `_native_field_resync!` only when `stepfun !==
donothing!`. Arbitrary callbacks remain conservatively synchronized even if
they happen not to mutate the field; only the known identity callback is
skipped. Windowing and user callbacks therefore retain the Phase-8 contract.

Rust RHS dispatch currently clones `field` for stage 0 and clones `ystage` for
every ordinary and dense-output stage to satisfy borrowing. Replace those
allocating clones with a panic-safe ownership transfer: temporarily take the
source `Vec`, evaluate the RHS while it is owned outside `CpuNativeSim`, restore
it before returning, and resume any panic after restoration. One shared
dispatch helper covers free/modal/radial/mode-averaged and both grids. This
must keep `native_step`'s `-2` panic containment and leave a usable simulation
after every contained panic.

Required tests cover zero allocations from the Julia snapshot after warmup,
accepted/rejected state preservation, stage-0 initialization, dense output,
window synchronization, the no-op callback bypass, and forced GC.

### 15.3 Resident QDHT BLAS policy

The resident radial constructor will initialize the already-loaded,
Julia-configured `libblastrampoline` directly; it must no longer depend on an
older `AMALTHEA_USE_RUST_QDHT` handle having populated Rust's `BLAS_API`
`OnceLock`. The provider is whatever Julia reports (OpenBLAS, MKL, or Apple
Accelerate), and documentation/diagnostics report it rather than assuming
OpenBLAS.

`AMALTHEA_QDHT_BLAS` becomes a three-state policy with `auto` as the default.
`auto` initializes BLAS and selects by workload; `1`/`on` force BLAS, while
`0`/`off` force the Rayon kernel even if another handle initialized
process-global BLAS. `auto` applies BLAS only above the measured work
threshold; `AMALTHEA_NATIVE_DETERMINISTIC=1` always forces Rayon and outranks
the BLAS policy.

The local one-core sweep measured real and complex transforms for
`n_r=2..256`, `n_time=2..4096`. Configured OpenBLAS won at every point (for
example real 256x64: 0.4745 ms Rayon versus 0.0421 ms BLAS; real 4096x256:
158.1 ms versus 8.90 ms). The conservative portable `auto` boundary is
`n_time*n_r*n_r >= 4096` multiply-accumulates: all repository radial workloads
are far above it, while tiny transforms retain Rayon rather than making an
unverified fixed-overhead claim for every provider. The Apple quick runner
records both sides around this boundary so Accelerate can be interpreted
separately. Real/complex transform, round-trip, deterministic-contamination,
and full radial-solve tests guard the policy.

### 15.4 Raman structure-of-arrays SIMD

The CPU ADE recurrence will store each of the eight step coefficients and the
two oscillator state components in structure-of-arrays vectors. CUDA retains
its packed `PrecomputedStepCoeffs` transfer representation, generated once at
construction, so the device ABI does not change.

The scalar loop remains the portable oracle. AVX2 processes four oscillators
per lane group after runtime `is_x86_feature_detected!("avx2")`; AArch64 NEON
processes two. Both use unaligned loads/stores, the scalar formula's multiply
and add order, a scalar tail, and scalar lane-by-lane accumulation of `q_new`
in original oscillator order. That last step preserves the total Raman
polarization reduction order even though recurrence updates are vectorized.

Tests compare scalar and selected SIMD kernels for 1, 2, 3, 4, 5, 49, 50, and
65 oscillators, multiple time lengths, and adversarial coefficients. x86
runtime dispatch and AArch64 compile/runtime NEON are separate gates. Plain
SDO and rotational Raman complete-step/full-solve comparisons retain their
existing ADE-vs-FFT tolerances and non-vacuity checks.

### 15.5 Julia modal fallback threading

`TransModal` will keep Cubature's adaptive subdivision and reduction order
serial. Only the independent columns in each vector callback batch are
parallel. Each scheduled task receives one permanently distinct
`ModalScratch`: its own `Modes.ToSpace.Ems`, spectral/time/polarization arrays,
noise arrays, FFT/Hilbert scratch, and cloned mutable response state. Output
columns are disjoint and no cross-node reduction moves into Julia threads.

Threading is enabled only when every response is recognized and safely cloned:
plain Kerr closures, Julia `PlasmaCumtrapz` rate objects without a legacy Rust
handle, and Julia `RamanPolarField`/`RamanPolarEnv` objects without a legacy
Rust handle. Nested mixture tuples are cloned recursively. Any arbitrary
closure, unknown response, or legacy Rust handle retains the existing
sequential callback. Task-to-scratch assignment is explicit rather than based
on `threadid()`, so task migration cannot cause two nodes to share scratch.

The one-thread result and a four-thread result must be bit-identical whenever
the cloned plan selects the same FFTW algorithm; the test environment uses
`FFTW_ESTIMATE` to make that guarantee explicit. Tests also cover native/Julia
equivalence, `full=false` and `full=true`, scalar/vector fields, plasma/Raman,
sequential fallback for a stateful closure and legacy handle, and forced-GC
stress.

### 15.6 Process-parallel scan topology

`QueueExec` gains `threads_per_worker=1` while retaining the zero-, one-, and
two-positional-argument constructors. Spawned processes receive
`--threads=N`; FFTW is set to the same bound and resident Rayon follows Julia's
thread count, preventing the previous implicit process x Julia x Rayon/FFTW
oversubscription. Existing external multi-session queues remain unchanged.

Queue filename derivation becomes stable and rooted in `Utils.cachedir()`.
`_runscan` uses closure-local `scanidx`/`qdata`, never function-global state.
Spawn/fetch is wrapped in `try/finally` so every process created by the call is
removed after success, callback failure, worker failure, or interruption.
Tests run simultaneous differently-named scans, assert exact-once execution,
failure marking and queue cleanup, verify no leaked workers, and exercise two
concurrent native simulations.

### 15.7 Apple quick runner and build policy

`test/performance_audit/run_apple_quick_test.py` is the single entry point. In
5--10 minutes it writes JSON plus a Markdown summary containing the M-chip and
performance/efficiency core counts, macOS/Julia/Rust versions, FFTW library,
configured BLAS provider, and thread environment. It times rotational Raman,
radial RealGrid QDHT, Julia modal threading, and a two-worker queue scan, with
1/2/4-thread rows where applicable.

The runner first builds the portable CPU contract, then one diagnostic
host-native/thin-LTO/one-codegen-unit artifact, and restores the portable
artifact in `finally`. It reports NEON Raman, configured-BLAS QDHT, and
process/thread topology separately. Thin LTO is not promoted to the production
profile unless both this local host and a real Apple run show at least a 5%
end-to-end gain with identical portability/correctness gates.

### 15.8 Implemented result and retained evidence

The allocation/ownership, QDHT, Raman, modal, scan, and runner designs above
are implemented. The matched ten-sample, core-2, one-thread medium fixed-step
rerun changed native medians as follows: mode-averaged rotational Raman
`1.48384 → 1.03398 ms` (30.3%), radial Kerr `19.6087 → 10.2834 ms` (47.6%),
radial mixture `19.7691 → 10.2726 ms` (48.0%), radial rotational Raman
`110.020 → 69.5207 ms` (36.8%), and radial shot noise
`41.5752 → 22.3505 ms` (46.2%). Julia-visible per-step allocation fell from
16,616–787,000 bytes to 96 bytes in every cell.

The matching adaptive-solve medians improved 31.1%, 49.6%, 49.7%, 37.9%, and
48.2% respectively; native solve allocations fell from 49,608–18,885,744
bytes to 480–1,088 bytes. Final-field errors remained within the frozen
`1e-6` tier (`2.43e-16` to `2.01e-7`). Explicit QDHT policy tests establish
`auto == on`, `off == deterministic`, BLAS-versus-Rayon agreement at
`rtol=1e-12`, and a non-identical summation order. Direct field synchronization
remained stable (radial +0.67%, tiny modal -2.02%, both within noise), proving
the solve gain comes from avoiding unnecessary transfers rather than changing
their semantics.

The Apple runner passed Python compilation, Linux `--allow-non-apple --dry-run`,
and its four-thread modal auxiliary check. This host cannot supply M-chip,
Accelerate, or NEON runtime measurements, so Apple JSON/Markdown results and
any LTO decision remain explicitly pending. Production release-profile flags
were not changed.

Reproduce the retained local A/B captures from the repository root (the
baseline command must be run before applying the source changes):

```bash
python3 test/performance_audit/run_matrix.py --size medium \
  --measurement fixed_step --fixture radial_real_kerr \
  --fixture radial_real_mixture \
  --fixture radial_real_raman_nothg_rotational \
  --fixture modeavg_real_raman_rotational --fixture radial_real_shotnoise \
  --minimum-samples 10 --maximum-samples 10 --core 2 --threads 1 \
  --timeout 3600 --output /tmp/amalthea-focused-fixed-step.json

python3 test/performance_audit/run_matrix.py --size medium \
  --measurement adaptive_solve --fixture radial_real_kerr \
  --fixture radial_real_mixture \
  --fixture radial_real_raman_nothg_rotational \
  --fixture modeavg_real_raman_rotational --fixture radial_real_shotnoise \
  --minimum-samples 10 --maximum-samples 10 --core 2 --threads 1 \
  --timeout 3600 --output /tmp/amalthea-focused-adaptive-solve.json

python3 test/performance_audit/run_apple_quick_test.py
```

## 16. v1.0.4 release-candidate preparation

Status: **historical candidate plan; v1.0.4 published 2026-08-29.**
The lead waived the Apple diagnostic for that release. The following describes
the original preparation checkpoint, not current release gates or authorization.
Current state is maintained in the BACKLOG resume queue.

The CPU optimization work is collected on
`codex/cpu-apple-concurrency-optimization`. Release metadata may advance from
`1.0.4-DEV`/`1.0.4.dev0` to `1.0.4` on this branch so package-build and Python
metadata match the eventual tag. Public installation examples, README
citation text, and `CITATION.cff` continue to name the actually published
`v1.0.3` until the release is created and its Zenodo record exists.

Only compact, canonical performance JSON files are release evidence. Raw
per-observation directories, stdout/stderr logs, and `*.field.bin` snapshots
are regenerable local artifacts (about 20 GiB in this checkout) and are
ignored. The audit's frozen upstream comparison remains pinned even though the
remote was refreshed for triage.

The branch can be pushed to exercise `run_tests.yml`, but no tag or GitHub
Release is authorized. A release requires all hosted jobs green, a real Apple
Silicon quick result, documentation/link checks, and resolution of the
upstream DOPRI weight-vector defect recorded in `UPSTREAM_TRIAGE.md`. That
defect must be corrected consistently in Julia, legacy Rust, resident CPU, and
CUDA, with order/FSAL/endpoint tests that do not rely on backend equivalence
against the same mistaken coefficients.

## 17. Dormand–Prince propagated-solution correction

Status: **implemented at `30d26fd`, released in v1.0.4.**
The following records the original defect and repair. The remaining false-mode
derivative/dense-output defects are addressed separately in §18.

Upstream Luna commit `1d7e4c3` establishes that the historical `dopri.jl`
names were reversed: `[35/384, 0, 500/1113, 125/192, -2187/6784, 11/84, 0]`
is the fifth-order DOPRI5 weight vector, while
`[5179/57600, 0, 7571/16695, 393/640, -92097/339200, 187/2100, 1/40]` is the
embedded fourth-order vector. The default `locextrap=true` therefore previously
propagated the lower-order state in Julia, the legacy callback Rust stepper,
the resident CPU backend, and CUDA. Their mutual equivalence cannot expose the
shared error.

The correction names these vectors `b5`/`DP_B5` and `b4`/`DP_B4` consistently,
retains the numerical error vector as `b4 - b5`, and forms
`yn = y + dt*Σ(bpropᵢ*kᵢ)` explicitly in every backend, choosing `b5` when
`locextrap=true` and `b4` otherwise. No propagation path may retain a final
internal stage as an accidental false-mode result. This makes DOPRI5 FSAL
exact—stage 7 is evaluated at the accepted fifth-order endpoint—and makes the
free quartic dense polynomial reproduce that endpoint. That repair left
deferred k7→k1 carry unchanged. It is valid for y5 only;
§18 repairs y4 derivative reuse while preserving the completed interval's
genuine k1 and k7 for dense output.

Independent tests use exact rational order conditions, the analytic exponential
ODE at two fixed step sizes, direct FSAL evaluation, and direct quartic
endpoint reconstruction. They require fifth-order convergence with default
local extrapolation, fourth-order convergence when disabled, and an endpoint
residual below `1e-12` for the fifth-order branch. Julia/legacy Rust/resident
CPU/CUDA tests then verify parity, rejected-step restoration, dense output, and
multi-step FSAL behavior without treating parity as the physics oracle. CUDA
execution remains subject to the real-device procedure in `AGENTS.md`.

## 18. Embedded-fourth-order derivative lifecycle and dense output

Status: **designed 2026-09-05; implemented and locally validated 2026-09-06,
delivery branch `fix/dopri-fourth-order`.** All eight CPU groups and the strict Julia CUDA/dense gate passed;
the 2026-09-06 PORT_LOG entry records results and expected skips.

The review reproduced two false-mode defects after §17: k7=f(y5) was reused
at accepted y4, and dense output approached y5 but returned y4 at the endpoint.
For y'=y², y(0)=1, h=0.25, the endpoint jump was 1.63508e-5 and the next-step
difference against a restart at the identical endpoint was 2.19353e-6.

Keep the two public propagation modes. On every `locextrap=false` attempt,
evaluate k1 from the actual starting field at the current time, in the new
interaction-picture frame (zero propagation offset). This costs one RHS per
attempt, including retries, but removes invalid FSAL reuse without adding
handle state or an FFI ABI change. Julia Stepper/PreconStepper, legacy callback
Rust, resident CPU, and CUDA must all follow this rule. Default fifth-order
carry/reframe behavior stays unchanged. Re-evaluation occurs at the beginning
of the next attempt, so the previous interval's k1/k7 remain intact for output;
rejected trials never commit their field. The CPU must refresh z-dependent
linop/norm state before evaluating the new k1. CUDA must route k1 through the
same geometry-specific RHS as its other stages, using resident scratch.

For false-mode dense output use the existing quartic polynomial P5(σ) plus
`q(σ)*(y4-y5)`, q=σ²(3-2σ), in the interaction picture, followed by the usual
linear propagation. Implement this as common weights
`interpC4_weights(σ, false)[i] = interpC4_weights(σ, true)[i] + q(σ)*errest[i]`.
q(0)=q'(0)=0, q(1)=1, q'(1)=0. Since y4-y5=O(h⁵) and q is bounded on [0,1],
the corrected extension retains uniform local O(h⁵) error, or fourth-order
dense accuracy, while reaching the propagated y4 endpoint. It does not claim
that its endpoint derivative equals f(y4). All four Julia interpolation paths
use these weights in false mode; no extra quintic stages are needed there.
True-mode quartic/quintic choices remain unchanged.

Validation must establish more than Julia/native parity: fourth-order nonlinear
analytic convergence and retained fifth-order analytic controls, continuity
approaching both endpoints,
independent reconstruction of the y4 candidate, and equivalence of a continued
step to a fresh solver initialized at the same accepted endpoint. Include a
nonzero linear operator to expose double-reframing, deliberately rejected
attempts and retries, repeated dense queries that leave stage history intact,
and a measured y4/y5 difference exceeding the assertion tolerance. Resident
CPU/CUDA optical tests require tight single-step/restart checks (~1e-13) plus
full-solve/dense agreement at the existing 1e-6 tier and explicit dispatch.
Run the Rust and affected Julia groups and strict real-hardware CUDA tests.
No publication, commit, CI-policy change, or optimization is part of this task.

## 19. Documentation ownership and recorded local validation

Design agreed 2026-09-06. Current work state belongs only in
[`BACKLOG.md`](../BACKLOG.md); this section records the implementation choices.

- Keep one authoritative home per fact: BACKLOG for current status/next action,
  PLANS (or an explicitly linked specialist design) for decisions and rationale,
  PORT_LOG for dated execution evidence, TESTING for validation commands and
  acceptance rules. Historical entries stay intact; their status is a dated
  checkpoint, not a second live queue. New summaries link instead of copying.
- Replace mandatory log line numbers and repeated decision narratives with file
  paths plus symbols, a design link, test commands/results, evidence paths, and
  unexpected gotchas. Put new decisions into the design first and link them.
- Add `python3 test/validate.py`: CPU by default, Rust group by default;
  `--groups` selects maintained groups and `--all` selects all eight. Always
  build the checkout release library and run Cargo tests, then use the existing
  `run_full_gate.py` scheduler. Validate nonempty group discovery before launch.
  Do not reimplement test discovery, scheduling, or Julia assertion parsing.
- Pin Cargo output to `amalthea/target`, use explicit CPU-off or required-CUDA
  build mode, preserve explicit RUSTFLAGS (empty by default for portability),
  and disable prebuilt downloads. Julia preflight must assert both package
  source and RK45 library resolve inside this checkout and dlopen the library.
- `--cuda` sets `AMALTHEA_REQUIRE_CUDA_TESTS=1`, requires real PTX at build time,
  and includes the Rust group even with other selected groups. Existing strict
  CUDA tests assert actual GPU dispatch. CUDA invocation requires host execution
  with the toolkit PATH prefix per AGENTS; the wrapper cannot grant escalation.
- Allocate a new evidence directory under `.rust_test_logs/validation/` on every
  invocation. Save revision/dirty status, platform/tool versions, selected
  groups, relevant effective environment (never the entire environment), local
  library SHA-256, exact commands, durations, exit codes, full command/worker
  output, and a machine-readable final status. A build/preflight failure stops
  dependent tests; a Cargo test failure still allows Julia evidence collection.
  Interruptions/errors must leave a non-passing record. Do not claim numerical
  tolerances from process exit codes; those remain test/log evidence.
- Verification: isolated orchestration regression tests for argument rejection,
  failure propagation, CPU/CUDA environment, local-path checks, and retained
  evidence; run the real default CPU gate. Hardware validation of the CUDA
  option is required before claiming it hardware-verified.

Implementation detail: each existing scheduler worker also writes a JSON sidecar
with its exact Julia command, assigned items, effective Julia/BLAS/OMP thread
counts, duration, and exit code. This covers environment overrides introduced
after the wrapper starts. Add orchestration regression tests to the existing
Python CI invocation so these safeguards remain exercised.

## 20. Julia-free Python distribution

The 2026-09-07 user roadmap authorizes a separate Julia-free Python frontend,
with full Julia-valid GNLSE/capillary coverage before a public Linux preview.
The design, lifecycle contracts, planned capability assignments, artifact gates,
and subsequent performance sequence are in
[PYTHON_NATIVE_PLAN.md](PYTHON_NATIVE_PLAN.md). This supersedes §4's parked
decision for this Python scope; it does not change the existing Julia ABI or
authorize separate CLI/free-space/step-index interfaces. Current progress and
the exact repaired-baseline gate belong in the BACKLOG resume queue.

## 21. Spline finder initialization repair discovered by the Python mode oracle

The standalone mode comparison exposed a pre-existing `Maths.FastFinder`
state defect. On its first interior query it initializes `ilast` but leaves
`xlast=-Inf`. A second, smaller interior query therefore searches forward
from the previous interval and evaluates the wrong spline polynomial.
`MarcatiliMode` probes its callbacks at 2.5e15 rad/s during construction, so
its first subsequent shorter-wavelength request can trigger this defect.
At 300 nm the default cladding returned 1.4764335922421132 instead of the
fresh FITPACK value 1.4877888688279677. Do not reproduce this history-dependent
bug in Python or relax the equivalence gate to absorb it.

Initialize `xlast` together with `ilast` on the first interior query. Preserve
the documented first-strictly-greater convention on backward exact-knot queries
by stopping at the last knot less than or equal to the query. Retain existing
boundary clamping and sequential scratch ownership. Test arbitrary/repeated/
backward histories against an independent binary search, BSpline evaluation
against Dierckx directly, and default capillary cladding after constructor
probing against a fresh PhysData lookup. Include a demonstrated pre-repair
error larger than 1e-13. Run the full recorded CPU gate because this lookup is
shared by material, pulse and response setup, then regenerate independent
Python fixtures and record any trajectory changes. This changes Julia setup
only; no Rust/C ABI or CUDA kernel change is involved.

## 22. Real-valued complex gas coefficient in gradient metadata

The exact-profile Python exporter exposes a Julia setup failure for carrier
N2O/CH4/SF6 pressure gradients: `gamma_QuanfuHe` returns ComplexF64 with zero
imaginary part, and `Capillary.make_linop` passes its scalar gamma0 directly
to the `ZDepLinopMarcatili` constructor's Float64 slot. Its vector gamma data
and derivatives already perform explicit Float64 conversion. The resulting
MethodError occurs even with the resident Rust backend disabled, blocking the
ordinary Julia oracle before propagation.

Convert scalar gamma0 with Float64 at the same setup boundary. Julia's checked
conversion requires an exactly zero imaginary part; do not silently drop an
imaginary coefficient or broaden native complex-core eligibility. Existing
Float64-valued gases are unchanged. No kernel, C ABI or CUDA implementation
changes are required. Test all three affected gases, both full/reduced models,
against generic Julia linear-operator construction from the same graded core
wrapped as a plain function. Require 1e-13 setup/operator agreement and native
single-step checks, full trajectories at 1e-6, and a non-vacuous gradient effect.
Run the recorded full CPU/FFI gate, then complete the interrupted profile oracle
and installed Python gates. Preserve the original failed export as evidence.
Profile wiring remains designed in [PYTHON_NATIVE_PLAN](PYTHON_NATIVE_PLAN.md#exact-scalar-capillary-profiles-and-gradients-2026-09-11).

## 23. Strict CUDA validation with a compatible temporary compiler

The lead reauthorized CUDA execution after repairing the driver. The installed
R595 driver responds to host probes, but the system CUDA 13.4 compiler emits PTX
that fails module loading with error 222. NVIDIA's
[release table](https://docs.nvidia.com/cuda/cuda-toolkit-release-notes/) pairs
CUDA 13.2 with R595, CUDA 13.3 with R610 and CUDA 13.4 with R615. Its
[minor compatibility guidance](https://docs.nvidia.com/deploy/cuda-compatibility/minor-version-compatibility.html)
specifically limits newer PTX on older drivers. The absence of the formerly
configured `/usr/local/cuda-13.3` is a toolchain issue, not a physics discrepancy.

Prepare an isolated CUDA 13.2.1 development compiler under `/tmp`, downloading
only required NVIDIA redistributable components and checking their published
SHA-256 values from the official release manifest. Preserve component licenses.
Do not install/replace a driver, change system symlinks or edit the user's PATH.
Select the compiler with the existing `NVCC` override and command-local PATH;
keep the prescribed `/usr/local/cuda-13.3/bin` prefix even though it is absent.
CUDA probes/builds/tests still run outside the sandbox.

First verify compiler/driver versions and a strict CUDA Rust smoke test, then
run `python3 test/validate.py --cuda --groups rust --max-workers 1` with
`AMALTHEA_REQUIRE_CUDA_TESTS=1` and `RUST_TEST_THREADS=1`. This changes the
compiler input, so it is a justified retry of the previous module-load failure.
Retain the failed CUDA 13.4 evidence. Do not modify kernels, ABI, tolerances or
enable fallback to make the gate pass. Record the exact compiler, linked CUDA
runtime libraries, GPU, library hash and numerical evidence. Existing Python
wheels and their full suites remain CPU-only and use separate frozen libraries.
If CUDA library PTX also requires a newer driver, any matching temporary runtime
components must use the same manifest/hash discipline and command-local loader
path; they must not replace host libraries. A remaining failure is recorded
explicitly and does not invalidate completed CPU-only wheel evidence.

## 24. Low-load scan and upstream maintenance (2026-09-20)

The lead is using both CPU and GPU for another workload. This unit permits
source review and short, single-thread checks only (at most one minute total
execution for focused validation); defer builds, propagation, numerical gates
and benchmarks until reauthorized. Preserve the existing uncommitted Python
frontend and installer work. No commit, push or issue comment is part of this
unit.

### Scan argument ownership

`Scan(name, args)` currently parses `args`, then re-enters the constructor
which reads global `ARGS`, overwrites the explicit selection and empties the
global vector to stop recursion. IJulia's kernel connection filename therefore
also prevents construction (upstream
[#317](https://github.com/LupoLab/Luna.jl/issues/317)). Separate execution
selection from assembling the scan's name, variables and arrays:

- Explicit `Vector{String}` arguments are authoritative and never re-read
  global arguments. `String[]` explicitly selects local execution.
- Outside initialized IJulia, default construction reads `ARGS`; nonempty
  `ARGS` still overrides a supplied `AbstractExec`, preserving the documented
  command-line override. Read a copy; never consume or mutate `ARGS`.
- In initialized IJulia (`Main.IJulia.inited === true`), implicit arguments
  are empty. Check the module and binding safely without importing IJulia.
  Explicit scan argument vectors still work in notebooks.
- `changexec` uses the assembly helper directly: internal SSH/cluster mode
  transitions must not reapply the preserved command-line arguments.

Regression cases cover repeated construction, explicit-vector precedence,
empty arguments, CLI override, input/global-vector preservation, variable order,
internal execution changes, and initialized/uninitialized notebook detection.
No workers, queue files or propagation are needed for these checks.

### Reviewed upstream API and checkpoint

GitHub reports upstream `master` at
`08a53b32cbb4d811b7df0a65fa56ea6f79957256` on 2026-09-20. Port the semantic
part of its merged [#434](https://github.com/LupoLab/Luna.jl/pull/434): expose
`Processing.spectral_phase` for all three existing `getφ` call forms and retain
`getφ` as an unexported deprecated forwarding method. Keep the current phase
formula unchanged. The `DataField` wavelength forwarding repair is already
present. The open [#442](https://github.com/LupoLab/Luna.jl/pull/442) changes the
phase algorithm; review it separately with analytic spectral tests before
adopting it. Check alias agreement, multidimensional input, and existing
grid/output dispatch without solving a propagation problem.

Track the reviewed full upstream SHA in `.github/upstream-reviewed.txt` and
make `upstream_sync.yml` compare against it, validating the SHA, its presence
and ancestry. Git errors must fail the job instead of masquerading as no drift.
Pass commit text through an environment variable to `github-script`, avoiding
JavaScript interpolation of commit subjects. Update this checkpoint only after
documenting every intervening commit's disposition in `UPSTREAM_TRIAGE.md`;
reviewed does not mean merged. The frozen performance baseline `0a52ffb` is
independent and must remain unchanged. Issue #67's existing DOPRI entries are
covered by §17/§18; the inactive Tsitouras file remains explicitly deferred.

Correct the stale live example-maintenance paragraph by linking its completed
repair record rather than repeating obsolete failures. Record focused evidence
and the deferred `io`/`fields` and native gates in the work log and resume queue.

## 25. Analytic audit of propagation frames and spectral diagnostics (2026-09-20)

The lead requested deeper code/math work under the same CPU/GPU reservation.
Allow a small standalone Rust test compilation using an existing dependency
artifact, plus source-selected Julia diagnostics, single-threaded/low-priority
and within one minute total focused execution. Do not rebuild the shared
library, run propagation workloads, access CUDA or run benchmarks. Preserve
the uncommitted resident/Python work. Full acceptance remains deferred.
The cached `num_complex` artifact was built by Rust 1.95 and cannot be loaded
by installed Rust 1.98.1. If needed, use an isolated offline mini-crate pointing
at `stepper.rs`, compiling only cached `autocfg`, `num-traits` and `num-complex`
with one job and a short timeout. Keep its target/lockfile in the ignored
evidence directory; no project build scripts or existing artifacts are touched.

### 25.1 Standalone Rust DOPRI accepted-state frame

`amalthea/src/stepper.rs::Dopri5Stepper` is a public Rust helper, currently used
by its unit test and Criterion benchmark, **not** Julia's resident or callback
solver. Its stages store physical derivatives at different stage coordinates.
For a consistent linear evolution operator `U(a,b)`, the final stage is

`Y7 = U(z,z+h)y + h Σ b5[j] U(z+c[j]h,z+h) k[j]`.

The implementation already computes this into `y_stage` and evaluates
`k7 = N(z+h,Y7)`. On acceptance it incorrectly recomputes
`U(z,z+h)y + h Σ b5[j] k[j]`, omitting the derivative transports. This corrupts
the accepted state and makes its reused k7 inconsistent with that state.
The existing test sets `U=I`, making the defect invisible.

Accept by copying the completed `y_stage`; retain rejection field ownership
and the existing k7-to-k1 carry. Document that input/output `y` and
stage derivatives are physical fields, and the supplied linear evolution must
compose consistently. Test: (1) nonzero complex linear propagation with a
linear residual, against the independent DOPRI stability polynomial and an
identity-linear control; (2) repeated nonlinear phase rotation with known
exact solution, fifth-order refinement and direct FSAL consistency; (3) reject
and retry without changing the field. Use tolerances tied to roundoff for the
polynomial/FSAL identities and fifth-order truncation for analytic trajectories.
Do not change the separate resident, legacy-FFI or CUDA solver implementations.

The first independent reject/retry test also exposed a controller error in
this same standalone helper. Its factor is currently
`safety * error^(-β1) * (last_error/error)^β2` with `β2=-0.04`.
This gives the history term the wrong sign and changes the current-error
exponent. Applied to rejection with initial `last_error=1e-4`, it approaches
`factor=1` at error about 27, so retries need never reach acceptance. Use
`safety * error^(-β1) * last_error^(-β2)` on accepted nonzero-error steps,
retaining the target-one convention and `[0.2,5]` accepted-factor limits.
Rejected finite-error steps use the fifth-order proportional shrink
`clamp(safety*error^(-1/5),0.1,0.9)`; nonfinite errors halve the step. Rejection
must leave accepted-error history unchanged. Add an unclamped PI-history
check, strict contraction on retries and nonfinite-RHS rejection. Preserve
the existing zero-error growth and absolute underflow threshold; no controller
policy change is made in the production resident/legacy/CUDA paths.

### 25.2 Center the spectrum before phase unwrapping

For a forward DFT with `exp(-iωt)`, samples centered at array time `τ` carry
`Eω = A(ω) exp(iφ(ω)) exp(-iωτ)`. Recover phase by multiplying the complex
spectrum by `exp(+iωτ)` **before** taking its angle and unwrapping along the
frequency axis. Unwrapping the raw spectrum first is ambiguous near the
half-window ramp's π-per-bin increment, and subtracting a ramp afterward
cannot repair lost branch choices. The previous §24 test used a positive-ramp
synthetic field to preserve legacy algebra; replace it with the negative-ramp
Fourier convention as part of this intentional numerical correction.

This agrees with the independently inspected open upstream
[#442](https://github.com/LupoLab/Luna.jl/pull/442), head `132b3d3`; adopt the
formula on the strength of analytic tests, not CI status alone. Test a real
FFT of a centered impulse, a chirped/off-grid-delay spectrum and multimode/
saved-position arrays. Phase at zero amplitude is undefined, and unwrapped
phase is defined modulo a constant multiple of 2π per spectrum; comparisons
in a supported band remove only that constant when necessary. Preserve the
existing absolute-frequency reference for envelope grids and both API names.
Record the old algorithm's error to establish that the regression is non-vacuous.

### 25.3 Time-bandwidth product after mode summation

`Processing.time_bandwidth(...; sumdims=...)` currently discards the keyword
for temporal width and omits it for spectral width. The intended observable is
`FWHM_t(Σ |Et|²) * FWHM_f(Σ |Eω|²)`, with the same selected axes summed in both
domains, while frequency/time remain the first axis. Forward the keyword to
both existing width functions; preserve the default per-mode result.

Validate with independently known Gaussian Fourier pairs of unequal widths.
For `Et_j = sqrt(w_j) exp(-t²/(2σ_j²))`, temporal and spectral intensities are
proportional to `Σ w_j exp(-t²/σ_j²)` and
`Σ w_j σ_j² exp(-σ_j²ω²)`. Independent scalar bisection supplies both half-widths;
their product in Hz is `2*t_half*ω_half/π`. The mixed-mode result differs
substantially from each single Gaussian's `2*log(2)/π`. Exercise integer and
tuple axes and retained save dimensions with real small FFTs and production
FWHM routines. Bound the sampled linear-interpolation error separately from
roundoff; do not use a propagation-equivalence tolerance for this observable.
The initial `N=8192`, window-256 diagnostic measured `2.741e-4` relative
sampling error, slightly above the planned `2e-4` width bound. Refine both
axes (`N=32768`, window 512 halves both Δt and Δω) rather than weakening that
bound. This remains four small FFT columns, not a propagation workload.
For the dimensionless `DiagnosticGrid` fixture, specialize its `getEt` override
on both `DiagnosticGrid` and `Eω::AbstractArray`. Keyword dispatch otherwise
conflicts with the package's `getEt(::AbstractGrid, ::AbstractArray)` method
when the complete `fields` group loads Amalthea.

## 26. Raman exponential-integrator cancellation audit (2026-09-20)

Continue the lead's mathematical review under the CPU/GPU reservation. Audit
`raman.rs::PrecomputedStepCoeffs::compute` against the oscillator's impulse
response, not another implementation of the same matrix-inverse formula.
Keep focused compilation/execution below one minute, single-core and low
priority, with an isolated source-selected CPU harness. Do not rebuild project
libraries, execute CUDA, run benchmarks or run full propagation gates.

### 26.1 Stable piecewise-linear forcing coefficients

For `q'' + 2γ q' + (ω²+γ²)q = Kω I(t)`, the causal impulse response is
`h(u)=K exp(-γu) sin(ωu)`. The homogeneous transition is `A=exp(MΔt)` with
`M=[0 1; -(ω²+γ²) -2γ]`. Writing `b=[0,Kω]`, linear interpolation of the
intensity gives the exact update

`x_next = A x + B0 I_old + B1 I_new`,

`B0 = ∫₀^Δt exp(Mu)b (u/Δt) du`,
`B1 = ∫₀^Δt exp(Mu)b (1-u/Δt) du`.

The existing inverse-matrix expressions are algebraically correct, but
subtract `A-I-MΔt`. At small `|ωΔt|` and `|γΔt|`, this destroys significant
digits in the forcing coefficients. Even the undamped ramp contains
`1-sin(ωΔt)/(ωΔt)`, whose relative roundoff grows as the inverse square of
the phase increment. A scalar decimal probe already shows relative errors
of about `6.7e-6` at phase `1e-5`; measure the actual Rust coefficients before
repairing them. Smaller sampling intervals must not erode this exact update.

For `(|ω|+|γ|)|Δt| <= 0.5`, evaluate the equivalent convergent series:

`v_n = (MΔt)^n bΔt/n!`,
`B0 = Σ v_n/(n+2)`,
`B1 = Σ v_n/((n+1)(n+2))`.

Use 24 terms with a two-component recurrence; no inverse matrix, small
exponential subtraction or runtime allocation is needed. In scaled coordinates
`(q,Δt*q')`, the dimensionless matrix has infinity norm at most 1.25 on this
branch, making the omitted series tail comfortably below Float64 roundoff.
Retain the existing closed form outside this branch. Compute the homogeneous
`a12=Δt exp(-γΔt) sinc(ωΔt)` with the unnormalized sinc limit at zero, then
`a11/a22=exp(-γΔt)cos(ωΔt) ± γ*a12` and `a21=-(ω²+γ²)*a12`.
This also supplies identity/zero-forcing at `Δt=0` and the well-defined
zero-frequency homogeneous limit for finite coupling. Do not change the
eight-field `repr(C)` layout, scalar/SIMD recurrence, GPU kernel or FFI exports.
CPU and CUDA coefficient consumers share this constructor, so GPU numerical
acceptance remains pending even though no device code changes.

### 26.2 Independent acceptance and deferred integration

Add Rust unit tests that integrate `h` and `h'` directly using composite
eight-point Gauss-Legendre quadrature, independently of the matrix series.
Cover undamped and damped oscillators, phase increments from `1e-8` through
order one, negative and `1e-50` coupling, physical frequency/time units, and
both sides of the series/closed-form boundary. Compare all four forcing
coefficients at `2e-13` relative accuracy for the nonzero fixtures; require
exact zero for zero-drive limit cases. Assert finiteness before maxima so
IEEE NaNs cannot be discarded by floating-point maximum reductions.
Check the homogeneous map against the analytic damped sinusoid and finite
zero-step/zero-frequency limits.

For the trajectory tier, run the actual scalar and available CPU SIMD
recurrences on affine intensities, whose interpolation is exact. Compare the
entire trajectory to direct convolution (constant-drive undamped cases also
have `q(t)=2K sin²(ωt/2)/ω`). Check small increments and grid refinement without
widening the existing scientific acceptance thresholds; prove a nonzero Raman
effect explicitly. Include damped small-step trajectories and a two-interval
control that exercises the closed-form branch. Preserve all red/green logs
and source hashes. Bounded
source-selected tests do not establish shared-library integration, the Julia
FFT-convolution comparison, Python wheel acceptance or GPU execution. The
recorded full native/affected-group and strict CUDA gates remain deferred
until the lead releases those resources.

## 27. Repository hygiene review (2026-09-20)

The lead requested a repository-hygiene check while reserving CPU/GPU time.
Audit only the Git-tracked and nonignored untracked working files, using
bounded, low-priority, single-core static checks. Preserve the substantial
pending Python/frontend, installer and numerical changes, frozen performance
evidence and append-only logs. Do not commit, stage, delete build artifacts,
alter dependency versions, run scientific tests or access the GPU.

Check whitespace/conflict markers; Python AST, TOML/lockfile, JSON and YAML
syntax; inline local Markdown file targets; filename case collisions; file
sizes; narrowly defined private-key/GitHub/AWS credential patterns (report
paths/rule names only); workflow permissions; and test-manifest discovery.
Ignored files and Git history are outside the credential scan. Syntax and
local-link checks are not full document builds, link-anchor checking,
dependency-vulnerability scans or proof that CI succeeds. Record formatter
drift without applying a repository-wide reformat to unrelated work.

Repair three observed gaps:

1. Add ignore rules for `.env` and `.env.*`, with explicit `.env.example`,
   `.env.sample` and `.env.template` exceptions; ignore Python type/lint caches
   and parallel coverage fragments. Keep the deliberately tracked frozen
   `test/performance_audit/upstream/Manifest.toml` explicitly exempt from the
   generic Manifest ignore. Preserve existing scientific fixtures and compact
   performance JSON summaries. Do not broaden ignores to source/data suffixes
   or whole agent configuration directories.
2. Extend the existing monthly Dependabot schedule to Cargo `/python-native`
   and pip `/python` plus `/python-native`. Keep the existing GitHub Actions,
   Julia and main Cargo entries. GitHub's current
   [supported ecosystems](https://docs.github.com/en/code-security/reference/supply-chain-security/supported-ecosystems-and-repositories)
   and [options reference](https://docs.github.com/en/code-security/reference/supply-chain-security/dependabot-options-reference)
   confirm these identifiers, including Julia; no unsupported-ecosystem
   correction is needed. Do not scan/update the frozen upstream baseline.
   These are local configuration edits; no remote bot run or dependency update
   is initiated by this unit.
3. Correct `amalthea/.cargo/config.toml`'s stale comments claiming that the
   vestigial runtime dispatcher can make a `target-cpu=native` binary portable.
   The executable may already contain host-specific instructions before any
   dispatch. Document the actual portable-build `RUSTFLAGS=""` override used
   by package/release builds; do not change compiler flags or optimization.

Validate ignore behavior against synthetic paths (without writing credential
files), parse the amended configuration, verify all update directories have
the matching manifest, and repeat whitespace checks. Static checks take the
place of no numerical gate; existing integration deferrals remain in force.
Keep current status in BACKLOG and dated measurements/limits in PORT_LOG.

## 28. Delivery boundaries after Python wheel acceptance (2026-09-27)

The tested Python source is the exact `fa71728` tree, which descends from the
hosted fourth-order repair `7f70784` and published `v1.0.4` base. Prepare a
clean, fast-forwardable integration checkout at each of those two commits.
Keep the original dirty checkout intact. Do not merge its later uncommitted
changes into the accepted Python candidate: changes to shared Rust or Julia
source would require new provenance and affected numerical/wheel validation.

Review the residual working files against `fa71728`, rather than treating all
dirty paths as new work. Group their current contents into coherent units:
standalone Rust numerics, Julia spectral diagnostics, scan/upstream maintenance,
static hygiene, installer with its documentation, timing manifests, and mixed
planning/evidence documents. The installer and its README/manual links travel
together; until the script is delivered on `main`, those links would fail.
Mixed documents need an ordered reconciliation that preserves the append-only
`PORT_LOG` and BACKLOG's live status. Keep the nine recorded rustfmt drifts as a
separate follow-up after the accepted wheel source is no longer frozen; a broad
formatting pass would change validated source hashes. No file deletion, staging,
commit, push or publication is part of this preparation.

For the Python public-preview review, use the [release contract](PYTHON_NATIVE_PLAN.md#release-contract)
and the exact-source sixteen-cell wheel and glibc evidence. Check the provisional
distribution name directly with PyPI at review time and again immediately
before any publication; a missing project endpoint is not a reservation.
The tested artifacts carry `0.0.1.dev0`, an internal-development description
and a Pre-Alpha classifier. Choose explicit public-preview metadata before
publishing. A metadata change creates a new source distribution and wheels;
rebuild and rerun the installed and offline artifact gates for that exact
candidate. The existing GitHub release workflow publishes Julia libraries,
not Python distributions. Publishing a Python package requires a separate,
explicit delivery decision and credentials/workflow design. Keep current
status in BACKLOG and dated review evidence in PORT_LOG.

## 29. Isolated Rust formatting follow-up (2026-09-27)

The lead requested delivery of the remaining checkout cleanup after the
accepted `fa71728` source reached `main`. The recorded hygiene review and a
fresh `cargo fmt --check` identify the same nine Rust files: five benchmark
sources, `amalthea/src/{io,lib,native}.rs`, and `python-native/src/lib.rs`.
Format only these files in a separate delivery unit after the pending
numerical/maintenance sources are captured. Check the changed-path set and
`git diff --check`, then require `cargo fmt --check` for both Rust crates.
No symbols, algorithms, dependencies, FFI layout or tests are deliberately
changed by this unit. Since some formatted files belong to the Python wheel
source map, the old exact-source wheel acceptance cannot be assigned to a
new formatted revision; the branch's installed wheel and scientific gates
must be collected at its new exact source before any release claim or main
integration. Keep current status in BACKLOG and execution evidence in
PORT_LOG.

## 30. PPT missing-library warning flag repair (2026-09-29)

`Ionisation._make_rust_ionization_handle` reads `Config.backend_config()` but
its missing-library branch still references the removed local variable
`use_rust_ionisation`. With the default native toggle enabled, an absent
library therefore raises `UndefVarError`, including during package precompile,
instead of returning `nothing` for the Julia fallback. Replace only that
warning guard with `cfg.ionisation`, preserving the existing explicit-opt-in
warning policy. No numerical formula, library lookup or FFI export changes.

Validate the actual function with a deliberately absent library path in an
isolated module and the real `Config` implementation: defaults, both toggles
off, native-only, and explicit ionisation with native on/off must return
`nothing`; only explicit ionisation emits the warning. Confirm the original
source fails this diagnostic, then run the repaired case and the recorded
`python3 test/validate.py --max-workers 4` CPU Rust/native gate. This is a
control-flow repair; existing numerical equivalence tests supply the unchanged
kernel/trajectory coverage rather than new numerical tolerances.

## 31. Delivery audit and Windows PPT cache publication (2026-09-29)

The lead requested delivery of remaining work and integration into `main`.
Audit local branch heads against refreshed `origin` refs, the working tree,
stashes, open PRs and hosted acceptance. No local-only branch commit or stash
remains; older feature branches are ancestors of `origin/main` (`fa71728`).
The remaining implementation is consolidated in PR #68 on
`delivery/pending-units-20260927`. Preserve historical branches and local
validation artifacts. Reconcile superseded live BACKLOG statements with this
inventory. Release metadata/publication and deferred GPU CI are separate work.

Prior PR run `36354046451` failed only Windows x86_64 Python 3.12: concurrent
PPT table construction raised `PermissionError [WinError 5]` in `os.replace`
while publishing an already computed table. Retain that run's artifacts and
collect the matching push run `36354043639` against exact source `8d1225f`.
PR artifacts record GitHub's synthetic merge SHA, so the existing collector
correctly rejects them against the branch-head SHA; preserve that refusal.
Repair publication under the [Windows cache design](PYTHON_NATIVE_PLAN.md#windows-ppt-cache-publication-contention--delivery-repair).
This is a filesystem change; numerical functions, tables and tolerances remain
unchanged. After focused tests and the required local gate, deliver the repair
and updated PR description. Require hosted wheel acceptance and affected CI
at the resulting source before merging PR #68. Do not merge a known failure
or treat the old accepted `fa71728` wheel matrix as validation of new source.

## 32. Launch preparation and exact-source release artifacts (2026-09-29)

The lead requested preparation for the next version while PR #68 completes
CI, including useful fixes during that wait, and selected the Julia-free Python
wheel launch on GitHub. Prepare an additive Julia minor
release, `1.1.0`, and an initial standalone Python beta, `0.1.0`, distributed
as GitHub assets. These are local candidate versions, not publication claims.
The existing Julia-backed Python wrapper follows Julia's `1.1.0` version.
Rust implementation crates retain their independent internal versions. No
commit, push, merge, tag, external announcement or publication is authorized
by this preparation request. PyPI remains a separate delivery decision.

Complete CHANGELOG's unreleased section from the actual `v1.0.4..HEAD`
changes; provide tracked release notes and an operator checklist under
`docs/dev/releases/`. Public installation instructions continue to identify
the published v1.0.4; candidate instructions must say they apply after launch.
Use the established concept DOI for the candidate citation without inventing
a release DOI or release date. Fix stale standalone acceptance, example and
support-matrix links and describe the Python candidate and its CPU/physics
boundary explicitly. Set Documenter's HTML page-source link branch to `main`
so a checkout without a discoverable remote HEAD cannot generate obsolete
`master` links. Validate the full local manual build without deploying it.

The current release workflow builds/publishes without checking the tagged
version or waiting for exact-source CI. Its manual trigger also reaches the
publishing job. Add a stdlib-only `test/release.py` helper with these seams:

- `metadata`: validate Julia/wrapper and Python metadata, public non-dev
  candidate versions, canonical `vX.Y.Z` tag equality, and tracked notes.
- `wait-ci`: select push runs from the named test/documentation workflows
  at the exact checked-out SHA (never a pull-request synthetic merge), wait
  with bounded duration and live progress, require successful complete runs
  and the full required test-job inventory including Apple and ARM64. Retain
  complete run JSON. The workflow must fail on missing, skipped, failed or
  cancelled required jobs. Optional benchmark-publication skips are expected.
- `stage-python`: independently invoke the existing sixteen-cell collector,
  require full-workflow success, recheck version metadata in every selected
  wheel, and copy the tested **sdist-rebuilt** wheel from each cell. Select
  the Linux x86_64/3.11 sdist whose actual digest was verified by that cell;
  differing archive timestamps across platforms do not imply identical bytes.
  Retain the collector and artifact provenance in the staged output.
- `checksums`: require the exact four canonical CPU libraries, sixteen
  candidate wheels and one source archive with no unexpected or missing
  files; create sorted SHA256SUMS.txt plus a revision/version manifest.

The workflow retains the existing four portable CPU builds, adds locked Cargo
tests, and stages Python artifacts downloaded from the successful exact-source
test run. A manual dispatch creates downloadable candidate artifacts only.
A correctly matched tag may create a **draft** GitHub release with the tracked
notes, after the same acceptance and checksum gates; the lead reviews and
publishes that concrete draft. No PyPI credentials, standing GPU CI, numerical
feature, speed claim or tolerance change belongs to this work item.

Before delivery, test gate rejection with adversarial run/job/version/artifact
fixtures, collect real previously accepted artifacts as a tooling diagnostic
at their own exact revision and prove old development assets cannot become
candidate assets, validate workflow structure/syntax and documentation
links, build the candidate wheel/sdist outside the checkout, and run available
installed numerical/offline coverage against independent retained Julia
oracles. Metadata changes require fresh exact-candidate hosted sixteen-cell
acceptance and minimum-glibc runtime evidence before launch; earlier successful
development wheels do not satisfy that condition. Record completed checks and
remaining launch gates in BACKLOG/PORT_LOG under their ownership rules.

For the lead-authorized commit/push, use a separate
`release/v1.1.0-preparation` branch based on the prepared `4763fc4` tree.
Preserve PR #68's delivery branch while its CI completes; pushing launch
metadata there would cancel the pending branch run and change its acceptance
target. The release branch must obtain its own exact-source acceptance before
integration. This delivery does not authorize a main merge, tag or publication.

## 33. Authorized v1.1.0 integration and publication (2026-09-30)

After reviewing the remaining merge and release steps, the lead explicitly
requested their execution. This authorizes PR #68's integration, the launch
PR, required commits/pushes, candidate workflow dispatch, the exact tested
`v1.1.0` tag, draft review/publication, public installation verification and
the resulting documentation updates. It supersedes the preparation-only
authorization checkpoints in §32; the acceptance gates remain unchanged.

Independently collect PR #68's repaired sixteen-cell push artifacts at
`4763fc4`, verify the full required CI inventory and current PR head, then
merge with a merge commit to preserve the accepted source's ancestry. Keep
the launch branch at its tested head while its fresh CI runs. Open its PR
against the integrated `main`, retaining separate source and evidence for
the launch metadata. Preserve existing branches and tags.

Use the maintained minimum-glibc helper with the pinned Debian glibc 2.28
root filesystem, matching managed CPython interpreters and a compatible
binary dependency wheelhouse. Verify hosted archive/wheel digests before
relocating their paths into the isolated runtime; retain the untouched hosted
manifests and a relocation receipt. Require the full installed numerical
suite and complete offline examples for all four Linux x86_64 interpreter
versions. A host glibc 2.39 run or an auditwheel tag cannot substitute.

After launch integration, require exact-main tests/documentation and review
the manually assembled candidate before tagging. Review the tag-created
draft's actual assets and their provenance, including minimum-glibc runtime
acceptance of the Linux wheels selected for publication. Publish only after
the checklist's gates pass. Verify public downloads/checksums and Julia's
prebuilt installation path with Cargo absent, then update the current-release
documentation in a separate branch. Record the actual publication date; use
a version DOI only if independently verified, retaining the concept DOI
otherwise. GitHub distribution remains the authorized scope; PyPI and the
deferred standing GPU CI are separate decisions.

### Publication link routing repair

The deployed manual uses `Documenter.HTML(prettyurls=false)`: the current
development Python guide responds at `dev/python_native.html` (HTTP 200),
while `dev/python_native/` returns HTTP 404. The prepared Python distribution
URL and versioned release body use the latter route shape. Preserve the
manual's established URL structure and correct these two publication links
to `stable/python_native.html`, rather than changing routing for every page.
The stable guide becomes available through the tagged documentation deployment.

The pyproject URL is distribution metadata, so its repair requires new
source/archive/wheel provenance and exact-source hosted/minimum-glibc
acceptance. Keep the original candidate's in-progress runtime gate at its
own unchanged checkout. Deliver the URL repair plus execution planning/log
in an isolated checkout of the launch branch so its fresh hosted CI can run
concurrently. Do not relabel the earlier artifacts as the corrected candidate.


## 34. Patched Python binding dependencies before v1.1.0 (2026-09-30)

The authorized release push reports two open runtime PyO3 advisories in
`python-native/Cargo.lock`: [RUSTSEC-2026-0176](https://rustsec.org/advisories/RUSTSEC-2026-0176.html)
(sequence iterator bounds) and [RUSTSEC-2026-0177](https://rustsec.org/advisories/RUSTSEC-2026-0177.html)
(closure Sync contract). The locked 0.27.2 version is in the affected ranges;
both are patched in released PyO3 0.29.0. The binding source does not directly
call the named `nth`/`nth_back` or `PyCFunction::new_closure` APIs. Upgrade the
runtime dependency rather than dismissing the alerts or claiming a demonstrated
attack through the project's APIs.

Use released PyO3 0.29.3 (the verified latest 0.29 patch) and matching pinned
rust-numpy 0.29.0, regenerate only
the Python crate's dependency lock, and preserve the core crate's lock/source.
Review the upstream 0.27-to-0.29 migration guide before build. New PyO3 modules
default to free-threaded support; annotate the private module with
`#[pymodule(gil_used = true)]` to retain this release's GIL-dependent behavior.
The matrix remains ordinary CPython 3.11–3.14, with no new free-threaded,
Python 3.15, ABI3, GPU or numerical support claim. Rust-numpy 0.29 targets the
NumPy 2 ABI, consistent with the existing runtime requirement `numpy>=2.0`.

Validate locked dependency resolution and the patched version inventory,
portable checkout/sdist wheel builds, existing analytic FFT/stepper/ownership/
exception tests and complete offline examples. Run the recorded native wrapper
as the required CPU/FFI safety gate. Do not add tests that duplicate upstream
security fixes, loosen numerical gates, or relabel parent references/artifacts.
Deliver only after local gates pass, then require new exact-source all-platform
hosted references/wheels and the four full minimum-glibc suites before launch
integration. The earlier metadata-only candidate becomes a superseded
checkpoint. Record new source/archive/wheel/dependency hashes and results in
PORT_LOG, update the launch notes/changelog and live queue, and continue the
authorized release procedure from §33.

## 35. Standalone Rust HDF5 initialization and required checks (2026-10-02)

Cloud setup exposed two failures hidden by optional HDF5 discovery in Cargo
tests. A fresh Rust process reads the predefined datatype globals before
`H5open` initializes them. The standalone queue test also assumes that
`ScanQueue::new` creates its file and that completion removes it, although
the queue operates on an existing `qdata` dataset and leaves cleanup to its
caller. Julia normally initializes HDF5 before entering Rust, masking the
first defect.

Call and check `H5open` before caching datatype IDs or constructing the
complex type. Reject invalid predefined IDs and failed compound construction,
closing the owned compound type on insertion failure. Do not call global
`H5close`: the library can be shared with Julia. Preserve the loader's
optional-runtime policy and the existing file/queue ownership contract.

The full native gate also exposes a library-discovery failure when Julia uses
a custom depot. Initialize `AMALTHEA_HDF5_LIB` from `HDF5.API.libhdf5` in
`Output.__init__` only when the user has not set an override. This selects the
same resolved library already loaded by Julia, including package preferences,
instead of guessing another version from a directory of cached artifacts.
Verify the existing native writer tests in a fresh custom-depot Julia process
without an override, and separately verify that an explicit override survives
module initialization.

Repair the standalone tests with isolated temporary files, explicit queue
data initialization, real/complex readback and persisted queue-state checks.
Add an explicit required-HDF5 test mode and a Julia launcher that passes the
resolved HDF5 library and its dependency search paths to a fresh Cargo test
process. Run the two tests serially there without preinitializing HDF5 in the
child. Include this gate after Julia dependency setup in the Rust CI jobs and
in the recorded local validation wrapper; ordinary Cargo-only use may still
skip an unavailable optional library.

Validate both reproduced failures, required-mode rejection of an unloadable
library, the full Cargo suite, and the affected Julia Rust/native and I/O
coverage. Record actual results and platform limitations in PORT_LOG, and
refresh only live release status/checklists from current GitHub evidence.

## 36. Bound native HDF5 transfers and preserve queue state (2026-10-02)

Manual review reproduced a preexisting safe-Rust buffer contract violation:
the HDF5 helpers pass `H5S_ALL` for memory and file spaces, allowing the file's
extent to determine how much memory is accessed regardless of slice length.
Query and own the dataset dataspace, require an exact element-count match,
and transfer through an explicit memory dataspace bounded by the supplied
slice. Check dimension-array lengths before C calls and reject incompatible
existing datasets. Keep zero-element and scalar transfers supported.

Require queue data to have the exact one-dimensional requested shape. Under
the queue's file lock, initialize only newly created data and preserve existing
progress; return null from the initializer on any open, shape or transfer
failure. Failed opens must never truncate an existing file. Validate all three
write types, integer reads, rank/extent errors, preserved queue state and
failure paths in the required standalone HDF5 gate, then run the full Cargo
suite and affected Julia native-output checks. File locks do not establish
global thread safety for a non-thread-safe HDF5 build.

Also update only the engine lockfile's `crossbeam-epoch` 0.9.18 to 0.9.21:
official RUSTSEC-2026-0204 identifies the old version as affected and >=0.9.20
as patched. The dependency is reached through Rayon; application use of the
vulnerable pointer-formatting path has not been established. Keep the Python
crate's already patched lock and separate CoolProp PR unchanged.

## 37. Native queue concurrency regression after release review (2026-10-05)

The HDF5 queue repair has serial persistence tests, while Julia's worker tests
exercise a separate queue implementation. Add a Rust integration regression
that starts independent processes against one native queue. Synchronize their
start, require each scan point to be claimed exactly once, and verify the
persisted completed state after reopening the queue. Concurrent initialization
must preserve existing progress. Bound child execution and retain diagnostics
on failure so a locking regression cannot hang CI indefinitely.

Use the current integration-test executable as the child helper; do not add a
production executable or change queue behavior. Keep optional HDF5 discovery
for ordinary Cargo users, but include the regression in the existing required
HDF5 launcher with Julia's resolved library and dependency paths. Validate the
existing five unit tests and the process test, then the full Cargo suite. This
follow-up does not alter the already tagged v1.1.0 candidate or establish
recovery of claims abandoned by a dead worker.

## 38. Offline verification of release minimum-glibc evidence (2026-10-05)

The minimum-glibc helper records each completed run separately. Release review
currently has to join those records to the current candidate and actual release
assets by hand. Add an offline `test/release.py verify-glibc` command that reads
four helper output directories, corresponding build directories, independent
Julia oracles, the candidate checkout and a downloaded assembled release. Keep
this follow-up isolated from the already tested v1.1.0 candidate; its unit
fixtures demonstrate verifier behavior, never runtime or release acceptance.

Use fixed CPython 3.11–3.14 cells, with gate directories named by interpreter
minor and build directories named `linux-x86_64-MINOR`. Resolve retained archive
and wheel files relative to their supplied build directory using recorded
basenames. Do not depend on old producer absolute paths, rewrite manifests,
relabel revisions, invoke network services, or change release workflows.

Require exact candidate versions/revision and source hashes, completed build
and full numerical helper states, matching manifest/reference/wheel digests,
the pinned rootfs provenance and actual loaded glibc 2.28 probe. Reuse maintained
oracle/source verification, JUnit parsing and offline-example checks. Inspect
raw JUnit, complete seventeen-example results and successful command records;
reject missing, failed, skipped, smoke-only or incomplete evidence. Bind each
accepted source wheel to the downloaded release manifest and identical asset
bytes. Save an independent JSON verification report, including inspected file
hashes and errors, while preserving all inputs and any existing output report.

Test relocated valid fixtures and adversarial status, version, revision,
source/reference/asset hash, probe, numerical, example and command-log failures.
Document the invocation in TESTING and the release checklist. No numerical
implementation, tolerance, PyPI, GPU or performance policy changes belong here.

## 39. Bound RK45 progress and format remaining time as a duration (2026-10-05)

The independent modal reference export at the v1.1.0 candidate logs
`Progress: 125.00 %, ETA: 23:58:40` after its fifth fixed step. The solver
deliberately steps while `tn <= tmax`; output samples are interpolated through
the requested endpoint, while accepted-step callbacks can see a later point.
Changing this stopping or interpolation behavior would change numerical and
callback semantics. The defect is only that the status message reports the
unbounded position and formats a negative remaining duration as calendar time.

Clamp only the displayed percentage and remaining duration. Format the ETA
with total hours, minutes and seconds so durations above one day do not wrap.
Retain the existing unknown-ETA threshold and display precision. Do not change
stepping, output, callbacks, status frequency or resumed-solve accounting.

Validate with a small external Julia script that captures every status line
for an analytic fixed-step solve: require bounded progress and zero final ETA,
all five accepted callbacks, and output through the requested endpoint. Check
duration boundaries directly without sleeps. Keep this low-impact display
repair separate from the already tagged release and its numerical gate.

## 40. Durable glibc 2.28 release acceptance (2026-10-07)

Two interrupted local sessions left the complete source-wheel numerical gate
unfinished. Add an explicitly selected branch-push workflow that runs the
unchanged tagged candidate's maintained glibc 2.28 gate on four independent
hosted runners. Keep orchestration and candidate checkouts separate, require
clean exact-source checkout and successful original required CI jobs, and
validate the original twenty-family oracle manifest and source inventories.
Retain both the original wheel-build metadata and receipts for relocation of
its five producer paths. Reuse verified source extraction and wheel checks.

Prepare pinned Debian rootfs and CPython standalone runtimes with authenticated
archive hashes. Resolve only binary dependencies for the target interpreter
and glibc baseline, authenticate their PyPI hashes, and inspect ELF imports.
Invoke the candidate's full checkout/source numerical and offline-example
commands in a network-isolated glibc 2.28 namespace without GitHub credentials.
Upload complete compact JSON, XML, logs, wheel and source archives, including
failure evidence, while excluding installed environments and runtimes.

Preserve the original oracle artifact in independently checksummed 24 MiB
transport chunks so clients with a 32 MiB file limit can reconstruct and
validate it. Test the new source/provenance/transport glue with tampered
fixtures. This CPU-only workflow never publishes, modifies a release, changes
the tagged source, or treats incomplete numerical runs as acceptance.

<!-- Held release designs retain their former link anchors; sections 37–40 are PR designs. -->

<a id="37-final-dependencyrepair-integration-and-v110-execution-2026-10-04"></a>

## 41. Final dependency/repair integration and v1.1.0 execution (2026-10-04)

The lead explicitly requested merging HDF5 PR #73, then CoolProp PR #69,
and continuing the release steps through publication. Preserve both tested
branch heads and merge commits without Co-Authored-By trailers. Recheck the
current heads and checks immediately before each merge; preserve the original
checkout's held documentation. Freeze the resulting main revision and require
its own tests/documentation rather than relabeling earlier candidate evidence.

Use a new dated evidence directory and clean source clone for this final
revision. Adapt retained orchestration helpers through explicit revision, run
and output parameters; do not overwrite prior receipts or retain the old
assumption that the final tree equals `89700c11`. Independently collect all
sixteen hosted wheel cells with untouched provenance. The lead questioned
repeating the already-passed numerical suites locally on 2026-10-04. Use the
hosted full numerical results and actual-glibc 2.28 binary-only installation,
dependency and complete offline-example checks for all four Linux x86_64
CPython versions. Preserve interrupted numerical logs as interrupted evidence;
do not claim their incomplete full suites passed. Supply binary
dependencies matching final CoolProp 8.0.0; verify tags/hashes and preserve the
old 7.2.0 wheelhouses. Obtain the matching CPython patch versions when necessary.

Dispatch the manual release workflow at frozen main, inspect all 26 assembled
files and checksums, and match selected wheels to accepted hosted bytes. Tag
only that reviewed revision. Require the tag's successful tests/documentation
and independently verify its draft's bytes, including actual-glibc 2.28
installation/offline compatibility of the four selected tagged Linux wheels.
Do not repeat the full numerical suites locally. Publish within the existing
authorization only after these gates pass, then verify public downloads, fresh
Julia/Python installations and the stable manual. PyPI and GPU delivery remain
outside scope.

Make orchestration durable across UI interruptions with timestamped receipts
and file-backed logs. Report milestones without identical status polls. Check
actual processes before trusting a running receipt; do not repeat successful
numerical suites or irreversible merge/tag actions.

Minimum-runtime compatibility may be reused for byte-identical tagged wheels:
require the same frozen source inventory, exact interpreter binary, pinned
glibc rootfs and binary dependencies, and retain the original completed
installation/offline evidence. Record the originating run and receipt
hash rather than presenting reused evidence as a new execution. Recheck both
checkout/source wheel digests against the tagged build. If either artifact or
the tested environment differs, run its installation/offline gate. The tag's hosted
checks, independent collection and actual draft inspection remain required.

Carry held local documentation into a separate publication documentation branch
after release. PR #73's HDF5 designs use §§35–36; preserve the distinct held
publication design under §38 with its old explicit anchor so historical links
resolve. Retain append-only logs from both branches and refresh the live queue.
Synchronize the original working checkout only after backing up its three
owned documents, preserving their named stash and the previous local library.
Require a fast-forward to the frozen merged main, reinstate the reconciled
development documents and rebuild its local portable CPU library. Preserve
the old release branch and all numerical evidence. After the publication
documentation merges, carry the owned logs before clearing that local diff.

<a id="35-publication-documentation-and-stable-manual-correction-2026-09-30"></a>

<a id="38-publication-documentation-and-stable-manual-correction-2026-09-30"></a>

## 42. Publication documentation and stable-manual correction (2026-09-30)

After verified public v1.1.0 publication, apply the already-authorized current-
release documentation updates on a separate branch from the integrated main.
Use the actual GitHub `published_at` date. Update README, the standalone
package README, Python and Julia installation guides, installer example/help
text, CHANGELOG, citation metadata and the operator checkpoint. Verify a new
version DOI independently; otherwise keep the existing concept DOI and make
no archival claim. Link the delivered release and its accepted assets.

The normal Documenter main deployment updates `dev`; `stable` points to the
latest tagged version. Thus a post-publication prose correction on main alone
would leave the stable installation guide's earlier v1.0.4 examples and Python
candidate wording in place. Rebuild the complete manual from the reviewed
post-publication documentation commit. Publish that generated documentation
into the existing v1.1.0 directory on `gh-pages`, preserving its site/version
metadata, aliases and other version directories. Use a normal commit/push,
record both the actual documentation source revision and the generated-site
revision, and verify the stable installation/Python URLs and their current
release links. Do not forge CI source/tag provenance, change the software tag,
replace release assets, or create a second software release for prose alone.
This follows [Documenter's versioned-documentation contract](https://documenter.juliadocs.org/stable/man/hosting/#Documentation-Versions)
and its separation of documentation corrections from immutable software tags;
the explicit generated-site update avoids triggering the strict
software-release workflow with a documentation build-metadata tag.

Build/inspect the full manual and check metadata/diff/shell syntax. Source
algorithms and binary metadata stay byte-identical; do not repeat numerical
suites solely for publication prose. Preserve required branch checks and
merge the documentation PR after its applicable gates pass. Record actual
publication, public download/installation and stable-site evidence in PORT_LOG;
BACKLOG is the authoritative resulting status and next-action queue.

## 43. Authorized open-PR completion and v1.1.0 publication (2026-10-12)

The lead requested completion of the open PRs before releasing v1.1.0.
Review the exact current heads, review discussions and complete hosted checks
for PRs #74–78. PR #78 retains the original commits from #74–76; prefer
integrating their reviewed union rather than applying the same changes twice.
Review the durable minimum-glibc workflow in #77 separately. Preserve source
commit ancestry, explicit merge messages without co-author trailers, and
unmodified raw validation evidence. Resolve documentation-only conflicts by
retaining every distinct design with its existing link anchor and append-only
execution entry.

Complete #75's real-evidence integration gate using #77's successful durable
CI outputs. Independently inspect all four numerical reports, runtime and
reference provenance, full offline examples, build/source digests, and the
actual draft wheel bytes with the maintained offline verifier. Synthetic
helper fixtures do not establish release acceptance. Use existing exact-head
full hosted numerical gates; run focused tooling and affected local native
checks when needed, without duplicating successful full numerical suites.

The existing v1.1.0 tag targets `41227f43`. The lead explicitly selected
inclusion of the PR changes and replacement of the unpublished tag/draft,
with rebuilt release acceptance, and authorized necessary commits, pushes
and merges on 2026-10-12. Preserve the old annotated tag object, release API
record, complete asset bytes and validation receipts before replacement.
Freeze the newly integrated source, require its own accepted artifact matrix,
and publish only its verified draft. Preserve the original checkout's five
owned documents and retained documentation stash.

Require completed exact-source tests/documentation, independent sixteen-cell
wheel collection, the four accepted minimum-glibc numerical cells, and actual
draft asset/checksum/metadata inspection before authorized publication. Verify
public downloads and fresh Julia/Python installations afterward, then apply
the reviewed current-release prose and stable-manual corrections. Record
commands, achieved numerical criteria, source/tag/merge revisions, actual
publication and any blocker in PORT_LOG; refresh the authoritative BACKLOG.
PyPI and standing GPU CI remain separate decisions.

## 44. Rebuild unpublished v1.1.0 from the completed PR source (2026-10-12)

The lead's explicit source choice requires the durable acceptance workflow
to accept a reviewed candidate beyond its original hard-coded `41227f43`.
Add manual dispatch with explicit candidate revision, source-test run ID and
independent oracle-manifest digest. Preserve the original pinned defaults
for the existing branch trigger and historical reproduction. Validate SHA
formats and positive run IDs before using them. Pass one explicit release
identity through source-CI, clean candidate/tag, oracle, transport and relocated
build checks; reject evidence from a different revision, run or digest.
The runtime gate and numerical/offline acceptance criteria remain unchanged.
Retain the authenticated CPython archive recipes and require their exact
patch versions to match the new build manifest; update a recipe only after
independently authenticating a different needed archive.

Integrate #77's original commits into the combined PR while preserving all
designs and execution logs, then add the bounded orchestration changes and
adversarial identity-selection tests there. Require the final combined head's
complete hosted checks before integration. Record the new final main revision,
preserve the old draft/tag, and dispatch manual release assembly at that
revision. Once its exact-source source-built wheel and documentation gates
and asset inspection pass, replace the unpublished tag as authorized. Run
tagged acceptance and dispatch the four full durable minimum-glibc gates
against the new tagged source run and reference digest. Independently join
their raw reports to the new draft bytes before publication. Do not relabel
the October 4/7 candidate's results as acceptance of the replacement.

Update the release notes for the incorporated progress/queue/tooling work.
Reconcile the held publication documents into the eventual documentation
delivery, preserving every distinct design anchor and historical execution
entry; their old current-state narration is replaced in BACKLOG after actual
publication. Fresh public installs and stable-manual corrections remain
required under §43. No published release or tag is replaced.

## 45. Authenticate CPython patches for replacement-release acceptance (2026-10-12)

The accepted new candidate's Linux build manifests name CPython 3.11.17,
3.12.15, 3.13.16 and 3.14.8. The original durable gate pins earlier patches
and correctly rejects that mismatch. Keep the software tag frozen at
`b2902f51`; update only the separate orchestration checkout used for
minimum-glibc acceptance.

Authenticate each matching non-stripped Linux x86_64 install archive against
the immutable [Python Build Standalone 20261009 release](https://github.com/astral-sh/python-build-standalone/releases/tag/20261009):
retain GitHub asset IDs, published SHA-256 digests and byte sizes, download all
four archives, and compare their actual bytes before adding pins. Keep every
original 20260929 recipe and default for historical reproduction. Add an
explicit allowlist of the four authenticated new patch recipes.

Select a recipe from the already verified/relocated build manifest's exact
`host.python` value. Require the requested CPython minor to match; reject
unknown patches before writing output. Pass that same build manifest to both
interpreter preparation and dependency resolution, so runtime version,
dependency markers and the original wheel producer agree. Bind CLI manifests
to the selected candidate revision. Do not accept arbitrary runtime URLs,
discover newer archives automatically or silently choose an older patch.
Retain the selected manifest digest in runtime/dependency provenance.

Run focused preparation/collector/release regressions, adversarial unknown-
patch and wrong-minor cases, real archive hash/size and interpreter checks,
workflow lint and relocation against all four actual accepted build cells.
Publish the orchestration branch separately; its manually dispatched full
glibc workflow must run the immutable candidate's unchanged numerical and
seventeen-example commands with the tagged source-run identity. The final
release remains gated on tagged CI, actual draft-byte verification and all
four complete minimum-glibc cells. Merge orchestration maintenance separately
with its applicable checks; it does not require another software tag move.


## 46. Bring Luna physics corrections into v1.1.0 (2026-11-13)

The user authorized adding Luna #455 and #461 and publishing v1.1.0 after
acceptance. Correct QuanfuHe single-particle susceptibility in Julia and
standalone Python, with independent reference-state refractivity tests.
Restore seeded one-photon-per-mode input noise for `shotnoise=true`; retain
`:input` as an alias and reject `:modified`. Reject nonlinear `noise_field`
construction while retaining native ABI/layout compatibility. Update native
noise tests to propagate noisy initial fields, rather than a constant noise
source in the RHS. Verify disabled noise, independent seeds, multiple modes,
carrier/envelope inputs, and Julia/native stepping.

Integrate PR #79's authenticated runtime selection. Run the maintained local
CPU gate and focused Python checks, then exact-source hosted platform checks.
Replace the unpublished v1.1.0 tag/draft only after preserving prior metadata;
rebuild all assets, require sixteen-wheel and four full glibc 2.28 acceptance
cells, verify actual draft bytes, publish, and verify public downloads. No
PyPI publication or standing GPU CI change is included.

## 47. Verify release artifacts inside the durable acceptance workflow (2026-11-13)

The managed workspace cannot download GitHub Actions ZIPs from its Azure
artifact-storage host; the connected file bridge is also unavailable to this
workspace. Keep the software candidate/tag frozen at `124dc5a`. Add a separate
orchestration-only verification job to the existing glibc workflow, where
GitHub artifact downloads are already part of the authorized release process.
Do not change environment network policy or numerical acceptance commands.

After all four runtime cells succeed, download their raw receipts, the original
references, the release workflow's assembled candidate and the actual draft
assets. Require the release producer's successful exact-source push run and
compare all 26 actual files byte-for-byte with that producer. Validate canonical
inventory, metadata, checksums and the sixteen-wheel evidence/source-run/oracle
bindings. Copy retained receipts without rewriting them and run the existing
`release.verify_glibc` against the actual distributed bytes. Retain JSON reports
and a bounded JSON summary in the job log; the job has read-only permissions
and cannot itself publish. A verify-only mode can re-inspect retained cells
without rerunning numerical tests if a transport/assembly repair is needed.

Run existing release/glibc refusal tests, new altered/missing/substituted-byte
and wrong-source tests, and actionlint before dispatch. The orchestration
branch skips automatic product CI: it changes no candidate numerical source,
and its explicit workflow validates the verifier plus all numerical/runtime
requirements. Publication still requires the frozen software tag's full CI,
four actual glibc cells and the final verified-draft report.

## 48. Native HDF5 close and concurrency handling (2026-12-12)

Extend §36 to cover completion of scan output and queue operations. Return a
close error for groups, datasets, dataspaces and files on the success path.
Always attempt cleanup on transfer failure and preserve the primary error.
Use consuming close for owned files and dataspaces, invalidating each handle
before the call. Drop provides best-effort cleanup on early returns. A failed
file close leaves persistence uncertain. Do not retry a queue transition or
claim rollback. Keep existing C status codes and the queue lock until close.

Serialize native HDF5 calls across independent files even with a serial HDF5
build. A shared Rust mutex protects individual calls after OnceLock startup.
Release it before user callbacks, file locking and nested helper calls. Julia
scan output also takes HDF5.jl's API lock to coordinate with its own calls.
Other clients using raw HDF5 pointers or separate copies of the Rust library
must arrange their own coordination. File locks still protect queue transactions.

Exercise a delayed file-close failure after a successful real close in a test
thread, invalid child handles and concurrent independent files with distinct
readback. Retain the separate multiprocess queue test and Julia round-trip
checks. No changes to numerical kernels or the on-disk layout.

## 49. Compare the native benchmark on one runner (2026-12-12)

The December alert compares different VMs. A local paired comparison of
the two revisions found no comparable effect. Runner image versions
differed, but the available logs cannot identify the cause. Retain the
published absolute series, the 150% historical alert and native dispatch
assertion. On main pushes, make a second 150% comparison mandatory against
the pre-push main SHA on the same machine. When this passes, report the
cross-machine alert as a warning. With no predecessor the historical check
still fails on alert. Keep all code execution in the read-only job.

Use the same current fixture in separate Julia processes with each checkout's
own package and locked portable library, fixed thread counts and FFTW
planning. Copy the resolved manifest for identical projects. Resolve changed
projects separately. Check the actual loaded library and abort on missing
or invalid measurements. Log CPU, toolchain and trial details. Keep the
existing best-of-five, 50-step metric so the public history stays comparable.
Validate acceptance at the threshold, refusal above it and malformed data,
then exercise the two real checkouts locally. Hosted confirmation requires
an authorized main push.

## 50. Pressure gradients with plasma or Raman (2026-12-12)

The Phase B dispatch review reproduced a correctness gap in single-mode
RealGrid propagation. `ensure_linop_at` refreshes the propagation operator,
normalization and Kerr factor for each z. Native plasma and Raman setters
receive the entrance density only. Raman damping may also depend on density.
The resident solver must decline these combinations until it can refresh all
response parameters consistently. Preserve the existing gradient Kerr path.

Before allocating a handle, raise `NativeIneligible` for a
`ZDepLinopMarcatili` with a mode-averaged plasma or Raman response. Use the
existing fallback in `solve_precon`. Apply this to two-point and multi-point
profiles, without inferring constancy by sampling. Keep constant-medium
native support, other geometries, FFI and solver math unchanged.

Verify explicit constructor rejection, actual fallback selection, first-step
and complete fixed-step fields against independent Julia-only runs. Require
a non-vacuous difference from the response-off control and continued native
Kerr selection. Exercise both ADK and molecular Raman. Keep the comparative
benchmark on the original revision separate from the candidate validation.

## 51. HDF5 propagation identity (2026-12-13)

Reject a mismatched or unverifiable checkpoint with ArgumentError and a
fresh-path suggestion before writing anything to an existing file. Open
existing files read-only during construction, skip setup writes for existing
scan and interface metadata and check a versioned SHA-256 identity in
meta/cache before returning any solver state. Keep the statistics/shape
check as a separate append guard. Legacy data remains readable.

Use resolved interface arguments (including physics, statistics and scan
configuration), grid, output schedule, solver controls and exact initial
field bytes. A new shot-noise draw is a different input. Recreate the same
seeded RNG for continuation. Low-level callers must supply a stable cache_key
covering their operators, callbacks and statistics to resume because arbitrary
Julia closures cannot be reliably identified. Use fresh paths for changes in
external state or custom function implementations. Preserve cache=false
overwrite semantics. Test genuine interruption through the stats callback
so both attempts enter run with the HDF5 output itself. Compare changed
energy, pressure and length to independent fresh runs and check file bytes
after each refusal. No integration math or FFI changes.

## 52. RDW phase matching (2026-12-13)

Share the single-mode and two-mode search. Scan 512 adjacent wavelength
intervals from the longest wavelength down, taking the first resolved
phase match (nearest the pump for the default blue-side range). Bracket
only finite samples of opposite sign. Refine in wavelength with Roots,
then require a finite absolute phase mismatch at the returned wavelength
of at most 1e-6 rad/m. This allows roundoff in subtracting propagation
constants of order 1e7 rad/m while excluding pole candidates. Treat domain
gaps and failed refinements locally and retain missing for no match. This
finite scan cannot guarantee isolation of arbitrarily close or tangent
roots. Test the argon cases, a pole-only interval, absent roots, a synthetic
discontinuity and the helium inverse. Recompute residuals independently.

## 53. GNLSE Kerr convention (2026-12-13)

Keep γ as the total material coefficient. The instantaneous part is
(1 − fr)γ even when the delayed response is removed. This preserves the
soliton power normalization already used in test/test_gnlse.jl and avoids
silently increasing the default Kerr strength by about 22%. Set fr=0
for full-strength pure Kerr. Document both APIs. No solver change or
rerun is needed for this clarification.

With no dispersion, loss, shock, Raman or noise, compare the complex
Gaussian envelope to A(t,0) exp(−i (1 − fr)γ P(t) z) using the prescribed
power and intensity FWHM. Verify actual Julia and resident selection and
both Python evaluators with omitted fr, zero and a nonzero override.
Require first-step relative error below 1e-13 and final error below
1e-10, with an explicit check against the wrong coefficient.

## 54. Gaussian peak power (2026-12-13)

Integrate the intensity profiles exp(−(t/τ₀)²) and sech²(t/τ₀) to obtain
effective durations √π τ₀ and 2τ₀. Reuse τfw_to_τ0 for width conversion
and shape validation. Keep the sech default and existing shape forwarding.
Check peak power, dispersion length, soliton order and fission length
from independent FWHM expressions through capillary_params and direct
helpers. No changes to propagation, FFI or pulse sampling.

## 55. Complete the v1.1.1 correctness phase (2026-12-13)

Align the Julia docstrings with the existing entry points. The scalar
GNLSE builder fixes the simple input to linear polarisation and exposes
no polarisation keyword. Capillary RealGrid and EnvGrid infer Raman for
N2, H2, D2, N2O, CH4 and SF6 when raman=nothing. Describe explicit
overrides and when rotation and vibration apply. Check the loaded docs
against both response builders and the public keyword behavior.

Keep the published version and citation intact while checking the local
working tree. Draft v1.1.1 rerun guidance and distinguish local CPU and
installed-wheel evidence from the final tagged release matrix. Follow the
[validation procedure](TESTING.md#5-commands) with fresh reference exports.

## 56. Prepare and deliver v1.1.1 (2026-12-13)

Follow the [release checklist](../releases/README.md). Retain the published
v1.1.0 citation in history before switching the candidate to the concept
DOI. Version Julia and its Python wrapper together at 1.1.1. Issue standalone
0.1.1 because the source distribution, docs, tests and native engine have
changed. Reusing 0.1.0 filenames would make distinct distributions ambiguous.
Keep CoolProp pinned. Use the exact source revision for the main push,
manual preparation, tag, checked draft and runtime verification.

The minimum-glibc helper must derive the tag and standalone package version
from the selected checkout and still verify the tag resolves to that SHA.
Use explicit workflow inputs for the CI run, revision and reference digest.
Verify the draft assets against the producer and all four runtime reports
before publication. Keep the previous release available and public install
examples on the published version until the new assets can be downloaded.

## 57. Share one pressure gradient per capillary setup (2026-12-20)

The [v1.1.1 profile](PORT_LOG.md#2026-12-20--v111-gradient-and-kerr-profiles--codex)
shows that mode and density construction sample the same CoolProp density
table independently. For a two-point or multipoint fill, call
`Capillary.gradient` once inside the high-level Julia setup. Pass the
returned graded core through the existing mode and polarisation expansion
and use its paired density function for the nonlinear transform. Keep the
original pressure for dispatch eligibility and saved arguments. Preserve
the existing standalone mode constructor used by the Python oracle exporter.

The shared spline uses the same uniform pressure grid, bounds, temperature
and interpolation as before. Restrict sharing to a single setup. Preserve
caller-supplied modes and construct the response density from the requested
fill even if a supplied mode describes another gas. Keep scalar pressures
on the existing constant path. No global cache, new FFI or solver changes.

Check identity of the shared profile across modes and independence across
setups. Compare density and index values to independent gradients, including
interior points and reversed pressures. Compare initial data, RHS and full
saved fields against 97d0ea15 on the envelope gradient benchmark. Measure
setup and solve separately with identical settings and the same library.

## 58. Reuse wavelength data in Python gradient propagation (2026-12-20)

Follow the [gradient profiling gate](PYTHON_NATIVE_PLAN.md#measured-gradient-workload--profiling-and-optimization-gate)
and the [v1.1.1 profiles](PORT_LOG.md#2026-12-20--v111-gradient-and-kerr-profiles--codex).
For a numeric radius and data-defined variable pressure, the carrier,
selected spectrum and first derivative bound stencil recur at different
positions. Silica index and gas polarizability depend only on wavelength
and material. Prototype bounded reuse of those pure functions in an isolated
worker. Retain only after demonstrating at least 5% complete-workload savings.

Use a separate four-entry LRU per built-in material function in a scalar
capillary setup, keyed by shape and exact float64 wavelength bytes. This
accommodates the three recurring spectra and a changing derivative stencil.
Keep the original arithmetic, adaptive derivative step and mode dispatch.
Recompute pressure, density, susceptibility, index and effective propagation
constants at each requested position. Exclude callable radii, callable
pressures (including any mixture constituent), standalone modes and modal
propagation. Never cache callback results. No shared process cache or FFI
changes. Compare independent installed wheels, derivative and operator
values, full saved fields, controls and adaptive counts. Exercise callback
order, changing input arrays and cache isolation.

The isolated installed-wheel prototype at `.rust_test_logs/python-gradient-97d0ea15/probe.py`
produced identical fields. Five diagnostic samples after warmup gave
189 ms baseline, 167 ms reusing silica and 144 ms reusing both materials.
Implement both using the existing first-derivative batching eligibility
check. Store only the unscaled material spectra and keep cached arrays
read-only. Confirm the gain with the independent paired comparison.

## 59. Output provenance during Julia setup (2026-12-25)

Collect the current commit once per output. Stream the same sorted, filtered
source bytes and header into one buffer. Keep branch, timestamp, hostname
and file reads fresh on every call. Check both output formats and compare
warm setup time and allocations with the same local worker.

## 60. Sampled GNLSE oscillator on CPU (2026-12-25)

Mark the combined response created for GNLSE SDO explicitly. For resident
CPU mode-averaged envelopes, sample the Julia response once at the constant
density, including its taper. Pass the unscaled causal half to a checked
native setter that zero pads and reuses the existing FFT convolution with
its dt and inverse normalization. Keep the gas ADE, CUDA and silica routes.
Check coarse-step and trajectory agreement with Julia and require all three
Raman grids to qualify without a method exclusion.

## 61. Fuse radial modal integrands (2026-12-25)

For constant built-in HE1 modes already eligible for Rust point evaluation
and reduced radial integration, cache a bounded set of normalized matrices
by exact radial node batch. Evaluate synthesis, nonlinear response and
projection with the polar Jacobian in Rust. Reuse matching node prefixes
only within the same RHS call, so no field data survives a step. SciPy
continues to choose all nodes and weights, count requested evaluations and
enforce the existing global L2 tolerance. Keep full angular, custom,
variable and forced Python paths unchanged. Test parity across grids,
polarizations, changed fields and evaluation limits. Compare both modal
workloads against the baseline wheel and independent Julia references.

## 62. Diagnose setup variance and streamline radial quadrature (2026-12-25)

Use the two isolated §59 copies, alternating paired workers on the same
core. Record elapsed, allocation and GC data from the same setup invocation.
Compare elapsed with GC time removed as a diagnostic only. Separate file
assembly from Git work before assigning a cause. Preserve the original
stability gate and the frozen audit.

For the §61 fixed radial projection, profile the cost outside the Rust
integrand. Specialize only the 1D GK21 pilot. Cache the whole interval and
two halves, with the standard Kronrod weights and SciPy's 10-point Gauss
rule. Evaluate each region in one Rust projection batch, reusing the
Kronrod values for the signed error sum. Keep the original 52 logical
node requests per region for maxevals and reporting. Split once on
componentwise failure. Share global real/imaginary L2 acceptance and all
adaptive retries with the existing integrator. Preserve other rules,
geometries and Python callbacks. Verify values, errors, budgets and fallback
against SciPy, then compare installed wheels on both modal workloads.

## 63. Constant HE1 modal setup (2026-12-25)

The §62 installed-wheel profile attributes most setup time to validation of
the power overlap. For internally built, constant HE1m modes the Cartesian
field is proportional to J₀(u₁ₘ r/a) times (sin φ, cos φ). Both components
are independent of azimuth. Use the existing radial projection with its
2πr Jacobian for this identity check, retaining both x and y, the original
error criterion and duplicate rejection. Keep the propagation space and
its explicit full/reduced choice independent. Use the existing batched
first derivative for the same internally owned reference mode, since the
constant profile and fixed radius cannot invoke user callbacks. Retain
scalar behavior and full validation for supplied modes, variable inputs
and all other families. Compare radial and full overlaps, check linear
operators against scalar evaluation, and validate installed trajectories
and setup timing against the preceding wheel and Julia fixtures.

## 64. Profile Rust radial batches (2026-12-25)

Instrument a separate copy of the §63 source wheel inputs. Time spectral
synthesis, temporal evaluation and reverse projection independently in
release mode. Exclude warmup and instrumentation from accepted benchmarks.
Keep the field layout, real/complex conventions, finite checks, node
budget, synthesis and projection summation order, and Julia comparisons.
Validate the chosen optimization against the uninstrumented §63 wheel
using the same paired modal fixtures.

The §64 trace measured 2.61/17.86/8.20 ms per vector solve and
1.04/9.64/3.73 ms per envelope solve in synthesis, temporal evaluation
and reverse projection. In the default fixture the 31-point signed rule
has 22 or 23 distinct radii after rounding. In the Rust binding compare
each node's Jacobian and entire geometry row by exact bits. Compact only
exact duplicates before synthesis and temporal evaluation, then copy the
first projected row back into each repeated position. Keep all original
output positions and weights for the Python reductions. Use contiguous
component slices to avoid per-frequency component indexing overhead.
Check repeated and nearly equal geometries against independent point
evaluation, including strided arrays and changed input fields.

## 65. Accumulate the radial GK21 rule in Rust (2026-12-25)

For the §64 projection, accept the existing 31 signed weights as an
optional argument. Accumulate projected complex spectra in node order,
including each occurrence of repeated nodes. Save the first 21 terms as
the Kronrod estimate and take separate absolute real and imaginary parts
of the final signed sum as the error. Return these two arrays to Python
in place of 31 field arrays. Reject invalid lengths, nonfinite weights
and nonfinite sums. Preserve the unweighted call for SciPy refinement,
other rules and small batch limits. Keep the 52 logical evaluations per
region, component split, global tolerance and adaptive controller in
Python. Check estimates and errors against the previous NumPy reduction,
including cancellation, changed fields and forced retries. Compare the
installed wheel against §64 and Julia on both modal workloads.

## 66. Repository test audit (2026-12-26 UTC)

Follow the [audit criteria](../TEST_AUDIT_LOG.md#review-criteria). Review
the harness first, then each scientific, interface and tooling case against
the behavior it should protect. Preserve the working tree at the start of
the audit as the comparison point. Keep the frozen performance baselines,
published release evidence and independent references unchanged. Record
case decisions and the coverage preserved by each consolidation in the
audit log. Validate the installed interfaces and both CPU and required
hardware paths locally. Treat platform-specific execution as separate
from review of platform-specific code.

### Discovery and trustworthy results

The full gate currently returns success for a group with no items.
The scheduler accepts the first summary-like row in a worker log and
collapses duplicates in manifest comparisons. A valid item can also mask
an unmatched selection in its bucket. Fail incomplete selections, keep
file-wide selection working, and require consistent Package counts even
on timing refresh. Preserve explicit Julia skips in the totals. Use the
real TestItemRunner detector as the independent source for manifest tests.
Check group coverage and unique identities, including secondary roots.
Use deterministic synchronization for progress tests and temporary
fixtures for scheduler examples. Validate with missing and mixed selections,
malformed summaries and the actual local gate.

### Validation tooling and artifact checks

Use local synthetic artifacts for independent negative controls. Mutate one
requirement at a time so a stale digest, an incomplete fixture or an earlier
failure cannot mask a broken check. Reject inconsistent pytest counts and
duplicate qualified case identities. Keep the minimum numerical test gates
for historical artifacts. Validate the actual archive payload, installed
bytes, measured metric and raw receipt tree. Ensure the synthetic transport
tests never write to real workflow outputs. Require finite nonempty data and
real numeric timing/error values for diagnostic acceptance. Include omitted
tooling tests in the existing Linux workflow jobs with their dependencies.
Keep release staging, network activity and external publishing outside the
audit. Do not change benchmark thresholds or recorded results.

### Julia-backed Python tests

Mock only the Julia boundary in fast wrapper tests. Give each case its own
symbol sentinel and call history. Compare the arguments actually sent to
Julia, including the translated keyword names, and check the real output
wrapper. Consolidate the separate ASCII/Unicode fake-shape checks with
the matching forwarding tests. Test lazy initialization separately. Keep
the integration availability policy and use the checkout path, local library
and fresh stepper hook as independent setup checks. Supply complete physical
inputs, compare the HDF5 and memory trajectories without shot noise and
match the actual invalid-gas error. Exercise HDF5 cleanup on exceptions.

### I/O, queues and shared fixtures

Keep all scratch writes within the test's lifetime and preserve global
arguments, logger, worker topology and user files even on failure. For
memory and HDF5 use deterministic, distinguishable values for each saved
time, component and statistic. Compare compressed and raw storage via
metadata and round trips. Require read-only rejection and the specific
intentional interruption before accepting a restart. Retain cache identity,
scan and byte-preservation controls. For queue tests verify exact attempts
and successful completions separately, including an observed failure,
per-worker thread settings and cleanup. Keep sequential repeats where
worker lifecycle is the regression, but share their fixture.

For mixture and polarisation symmetries check response magnitude and
propagated fields. The scalar/vector ADK regression currently compares
only the initial plane. Compare both planes for 0 and 45 degrees and show
that removing plasma measurably changes the final scalar result. Use an
independent mode normalization with a quadrature error bound for stats.

For the vector plasma case preserve the original 50 mm run, check finiteness
of the full trajectory and use a saved 15 mm plane for rotational symmetry.
This gives measurable plasma action before strong self-compression and
sensitivity to the adaptive step sequence. Verify the exact starting plane
and use a Kerr-only control at the same positions. Isolate native FFTW
wisdom with Scratch's temporary directory override and exercise the
resulting steppers. Use deterministic calendar offsets, nested values,
duplicate refusal and a fresh named tuple for the utility tests.
Investigate ambiguous overwrite behavior in a separate temporary directory
and preserve a reproducer in the audit log. Keep changes to user data
semantics out of the test audit.

The convergence probe also established a configuration for comparing
**all** saved planes through 50 mm. Use transverse tolerance 1e-6 and
solver tolerance 1e-8 in this test only. Both angles then follow the same
accepted steps and have a maximum relative discrepancy below 5e-13 on
this host. Keep the 15 mm physics control and the 1e-6 trajectory limit.

### Field generation, gradients and diagnostics

Parameterize real and envelope cases without sharing mutable fields or RNGs.
Keep the physical input, tolerances and propagation length of each case.
Check pulse centres to sample precision for both signs, and distinguish
signed spectral phase from a phase magnitude. Check chirp direction with
a measurable separation. Retain mirror-specific GDD and compression
oracles. For noise verify photon energy per bin via Parseval, both DFT
conventions, signal masks and the actual default. Keep independent phase
and time-bandwidth references distinct from public dispatch tests.

Use one gradient fixture per grid and fill, with constant, two-point and
array pressure controls. Keep the analytic β₁ tolerance and historical
precision regression. For processing, compare arrival times at both bands,
analytic power and resolution across both grids. Use deterministic scans,
verify every pressure and energy, and check contents of collected outputs.
Do not depend on wall-clock timing, accidental FFT roundoff or shared files.

### Nested Julia evidence

Allow the existing Julia bucket runner to write an optional TOML record
per successful worker under `AMALTHEA_TEST_REPORT_DIR`. Collect the actual
test-set path and direct pass, skip and expected-failure counts after the
runner completes. Count child results separately to avoid inflated totals.
Use unique paths and no shared writer. With the variable unset, leave
normal command output and the default file set unchanged. Reconcile the
records against the scheduler and Package summaries, including repeated
test-set labels and additional hardware or threading runs.

### Propagation and multimode controls

Use a physical third-harmonic band and an independent cubic response
to distinguish Kerr conventions. Require a causal and nonzero Raman
response, bounded integral error and actual gain and polarisation in
every retained gas/grid combination. Check intermediate soliton evolution
as well as recurrence. Keep the independently validated Raman shift.
Use deterministic, noise-free linear inputs and show measurable dispersion
and loss. Compare both sides of a focusing radial beam and an asymmetric
intermediate plane because comparing only symmetric endpoints can accept
an unchanged field. Retain separate Cartesian cuts and convergence bounds.

For modal propagation share a single reference where the input mathematics
is identical. Keep both quadrature geometries, the LP11 area factor and
no-coupling controls, and require nonzero nonlinear action. Use the
envelope Kerr response for complex envelope fields. Check both the
intended polarisation split and the mode-summed field. Test task-local
scratch storage for aliasing and run stateful callbacks at interior and
boundary points. Scope logging and backend selections to each test.

### Interface fixtures and defaults

Exercise the requested modes in each polarisation variant. Measure at
the actual input plane, check whole energy distributions and compare
distinctly populated modes after regridding. Guard propagator forwarding
with observable effects and an independent overlap normalization. Check
real and envelope defaults for every gas including explicit rejection
of unsupported air Kerr data. Confirm shapes, finite evolving fields and
native dispatch where claimed, specific invalid-input errors, measurable
temperature changes, and every documented ASCII alias. Scope logger
changes and preserve all supported entry points.

#### Radial grid convergence

The waist spans only 1.28 nominal intervals on the old 128-point,
4 mm grid. Compare 128 and 192 points at fixed radius, then extend the
radius with fixed spacing. Use 240 points at 5 mm to resolve the beam
and reduce edge reflection. Keep the original endpoint limit, add
both quarter planes and the input, and transform only the measured
frequency slice. Avoid a paraxial comparison at the under-resolved
waist itself. Check a change relative to the input.

### Physics tests

Use analytic identities and direct measurements wherever available.
Separate mathematical error paths from unrelated test sets. Compare
absolute spline errors on both sides of zero. Retain the maximum-crossing
noise stress, with a local RNG. For Gaussian draws compare small seeded
samples against the distribution's defining affine transform for every
shape, then check a bounded population with a sampling-error allowance.
Keep the default RNG path as well. Use actual signed FFT bins and a
nonuniform counterexample, independent DC/Nyquist reconstructions,
all temporal grid fields and two geometries. Probe the THG operator
flag as well as the grid, clear outputs with sentinels on each call and
compare both components, including attenuation and a nonconstant
pressure gradient. Report implementation discrepancies separately.

For physical parameters retain cited reference values, explicit
units, ordering, realistic domains and boundary limits. Use reproducible
interior and boundary samples, quadrature error estimates and
independent symmetries, loss, scaling and normalization controls.
Require actual changes across a taper, exact initial conditions and
finite nonempty results. For ODEs check signed time, analytical solutions,
accepted and rejected trials, callback state, stepper selection,
dense interpolation, convergence and endpoint behavior. Scope any
environment, material registration and cache files to each test.

#### Independent mode integrals and reconstruction

Replace the duplicate circular and rectangular normalization code with
a single helper integrating the raw field intensity and its square.
Retain the two existing cubature libraries. Reject non-finite values
and large integration errors before comparing N and effective area.
Check the correct Jacobian, taper scaling, real and imaginary loss,
component order and clipping. Reconstruct injected HE and TM modes
from the saved metadata and require the full ordered list, including
polarisation. Use four distinct low-level modes instead of three repeats
of the same mode. Keep the explicit nonorthogonal rejection separately.
For off-axis measurements use polar coordinates and require the full
spatial grid, component, time and amplitude information. Verify taper
sensitivity against a straight fibre of equal length and energy.

### Executable examples and auxiliary checks

Keep the ten shortened physics scripts in the low-level smoke test,
including the two historical regressions. Evaluate parsed syntax in
fresh modules without importing package names that the script itself
forgot. Strip only display imports, stop after the actual solver call
and test the saved trajectory. Require all 201 physical planes, a finite
nonzero input and evolution. Isolate files and random state. Verify the
HDF5 example on disk too. Exercise misleading text and removed runs as
negative controls. Preserve the documented distinction between a physics
smoke, full demonstrations and plotting. Treat examples, doctests,
release smokes, fixture exporters and benchmark correctness assertions
as separate consumers, including their selectors and failure behavior.
Preserve frozen measurements, external publishing boundaries and the
existing performance thresholds.

### Native tests and shared controls

Separate ABI availability, installer policy, dispatch and numerical
results. Validate each actual kernel against a Julia implementation
with the relevant native option disabled, a closed form or a separate
calculation. Distinguish a forced constructor from a public API choice.
Reset backend observation before the call being tested. Check eligibility,
dimensions, data type, actual nonzero action, sign and boundary behavior.
Test one step, accepted trajectories and physical controls separately.
Use fixed steps where required for cancellation, retaining adaptive
coverage. Keep diagnostics tied to the identity of each combination.

Guard a missing optional backend once, with the entire dependent body in
the other branch. Require the local library in the validation gates.
Use fresh RNGs or explicit data, avoid shared writable files and close
handles safely. Prefer a common fixture when two tests differ only in
model or grid. Retain distinct geometry-specific conditions, sign and
normalisation conventions, exact comparisons where promised, callback
counts, teardown, data layout, fallback diagnostics and negative controls.
Check CUDA selection and actual device execution on the host. Exercise
skip policies independently on CPU-only builds.

#### Native stepper controls

The solver takes a step beyond the requested distance to bracket it.
Compare both the original accepted state at matching times and the
interpolated field at the requested distance. Count accepted trials,
check clock advancement and reject comparisons of two unchanged inputs.
Separate the embedded fourth-order path, fixed-step physics comparisons,
adaptive controller decisions and public dispatch. Observe actual selection
instead of inferring it from rounding differences. Require the specific
ineligibility reason in each rejection test. Use nonconstant density with
matching endpoints to exercise the midpoint. For PPT, a Julia stepper
can still evaluate the Rust lookup table via an enabled rate handle.
Construct the reference with both handle switches off or compare with
a separately constructed pure Julia response. Keep the physical control
at the same distance, field, grid and linear operator.

#### Per-kernel interfaces

Use the package's own local release library path and visible optional
skips. Test the enabled handle, no fallback warning, and a fresh disabled
reference. Compare all active bins and both parts of the index against
scalar calculations and the production Julia batch. Check the beta
relation, loss magnitude, zero loss, z-cache replacement and reuse.
Track disagreement of the reduced Marcatili scalar and batch loss signs
separately. Preserve the signed Julia/Rust batch comparison. Use signed
PPT knots, both adjacent floats and subarray fallback. Compare Raman
against FFT convolution with both a whole-field bound and strong-point
relative bounds. Exercise additive output, sign, density scaling, state
reset, ineligibility and teardown. For QDHT use a seeded complex matrix,
independent normalization and both policy settings. Observe the actual
legacy callback stepper and compare with a fully isolated Julia solve.

#### Spatial, modal and threading tests

Use the same non-negligible input for a parity check and its physical
control. An off/on comparison at a different energy cannot demonstrate
sensitivity of the comparison with Rust. Sample the beam waist with
multiple transverse points. Use rectangular grids for axis order and
larger grids for the parallel FFT seam. Preserve each geometry's original
step and trajectory bounds, with an explicit fixed-step check for large
cancellation. When comparing threads, require identical bits from
independently constructed one- and four-worker runs at the last accepted
state and requested distance. Collect between calls and while native
objects are alive, verifying every cycle. Use separate Julia responses
with both PPT switches off. Prove that the native handle roots the same
rate object until teardown.

Keep both configured BLAS and row-parallel QDHT tests and their automatic
policy boundary. Prime legacy and resident handles in both orders, check
the deterministic override after legacy initialization and restore the
default. Distinguish kernel availability, policy and numerical agreement.
For multi-mode inputs verify the spatial projection, component mixing
and quadrature shape on a non-symmetric signal. Differentiate controls
for density, mixture composition, Raman, plasma and noise from plain Kerr.

#### Cold package loads

The legacy Rust callback stepper needs Julia function pointers set by
`RK45.__init__`. Package precompile examples run before those pointers
exist. Scope its opt-in off around the package import for both Julia
test entry points and both Python preflights, then restore it before
selection. Check the exact loader from an empty package cache and a
conflicting parent environment. Keep direct package loading as a
separate product finding. This concerns test process startup only.

#### Shot noise

Use the actual transform's data when checking the withdrawn nonlinear
noise option for mode average, modal, radial and Cartesian propagation.
Keep both grids, the public seeded capillary path and explicit radial
input addition. Compare independently seeded setups to a noise-free
field plus the expected sample. At a common accepted step require both
backends to resolve the noise signal above the agreement bound. Test
persistence at a requested distance with fixed-step interpolation.

#### Modal projection controls

At θ = 0 the TM projection is x-only. Retain y as an exact inactive
control and require an active x solve. Keep the full angular TM integral
on y. For the vector Kerr fixture compare its two-component response
with the y-only projected cubic at a known rotation. At fixed orientation
the scalar projected amplitude scales as cos⁴(ϕ) including the final
projection. Use both equal and unequal x/y amplitudes, and measure HE12
power originating from a pure HE11 input. Exercise the physically matched
envelope Raman rejection in addition to the field-response grid guard.
Reuse the HE11 full trajectory for its radial comparison. Consolidate
shared worker setup while retaining the separate default-budget GC run.

#### Longitudinal and wrapped modes

For both antiresonant wrappers require an observed public native solve,
distinct wrapped dispersion, an accepted step and HE12 transfer at
a common distance from identical spectra. Use the original nominal
step as an explicit accept/reject comparison if the tighter core rejects it.
For tapers, compare the radius profile with both analytic endpoints
and a constant-core trajectory. Separate the TM inactive y projection
from x and directly check both HE modes.

For pressure profiles use the actual kernel return status, fresh
sentinels, a 1024-bit derivative, density at and between knots, and
a constant-fill control. Resolve interior bends against a two-point
fill with identical endpoints. Keep the generic gradient operator for
each complex-valued coefficient with zero imaginary part. Diagnose
trajectory bounds using matched linear solves. For free space separate
the gradient, varying normalisation and nonlinearity on a resolved beam.

An additional zmax probe found that a dense query on a tapered guide
uses a stale propagator even for a zero projected field. Keep accepted
states at exactly matched positions as the profile test for this branch.
Preserve the dense failure separately, comparing linear-only probes at
the extra stage's node and a different query position. Check the same
selection in Cartesian free space. Leave the implementation for the
linked product investigation. Use ordinary dense checks for graded
capillaries, whose final propagator explicitly handles a variable fill.

#### Gas mixtures

The original equal-density Ar + Ar controls can hide swapped factors.
Keep them to cover the single-species limit and controller comparison.
Add unequal Ar + Kr with both densities and susceptibilities distinct.
Compare net polarization with the independent sum of density-weighted
Kerr terms. Drop one response while keeping the input, dispersion,
normalisation and projection identical. Preserve the native half-density
physical comparison for modal and free space, but do not use it alone
to infer that both species contributed. Check each geometry's rejection
of a missing response entry and a duplicated Kerr response.

#### Raman propagation

Preserve GNLSE's enabled noise and shock defaults with fresh generators
using one seed on both sides. Isolate the delayed response from launch,
instantaneous coefficient and dispersion. Distinguish silica broadening
from a sampled single oscillator, check the three actual temporal
resolutions and keep first-step, continuation and final-distance checks.

Use Julia FFT convolution with no legacy handle for each molecular gas.
Require rejection and a common accepted retry wherever the former
single-step comparison used unchanged input. Check all 49 rotational
lines, physical H₂ dephasing and a no-Raman control at fixed density.
Separate harmonic selection from Raman presence. Use a time grid with a
resolved third harmonic where necessary. Keep the tighter single-step
and full-solve criteria for method agreement, and require the isolated
signal to clear them. Share spatial projection, use sampled beam waists,
retain exact radial worker parity and remove repeated active solves.

#### Dense output and explicit device checks

Use a single fine Julia integration per step size, sharing the reference
between Julia, CPU, an independently reconstructed seven-stage quartic
and CUDA. Keep the five interior fractions and all halving ratios,
checking that the coarse discrepancy clears round-off and decreases.
Exercise the three constant spatial geometries with a measurable nonlinear
signal and a quartic comparison. Confirm dense output does not modify
the accepted state or next step. Preserve the existing GPU propagator
gate with a direct exponential and the original CPU comparison.

Gate optional device tests on an isolated small resident allocation
with no geometry setup. Treat a missing library or null probe as fatal
when CUDA is required. Allow every setup error, failed assertion or
wrong backend after this probe to surface. Never catch arbitrary
exceptions as device absence. Restore selectors and release native
handles after every trial. Compare actual backend tags on both sides.

#### GPU dispatch policy

Make each automatic threshold explicit and exercise the neighboring
sizes on the matching response in addition to naturally sized inputs.
Check both absent and disabled master flags, all three override modes
and default selection. Build real transforms with public constructors.
Consolidate repeated unthresholded ADK and disabled-mode checks. Cover
the Raman oscillator capacity with 63, 64 and 65 and verify all four
manual-only Raman policies. Require actual CPU steps below thresholds
and for forced-on fallbacks. The low-level envelope plasma construction
only demonstrates dispatch, since the Julia reference cannot propagate it.

#### CUDA mode-averaged trajectories

Keep the three independent case IDs. Compare actual stage buffers with
the CPU native and Julia derivatives, including all seven after a fixed
step. Check both the accepted state and output at the requested distance,
the controller history after a rejection, and the first accepted automatic
retry. For the fourth-order embedded solution compare copied interpolation
results at two fractions and on a repeated query, a restarted solve and
all 21 output slices. Observe both public solver choices at all 11 saves.
Use a Julia-only rate function for plasma. Separate the plasma contribution
from Kerr with equal launch, grid, density and dispersion. Retain weak
argon for the original rejection and add a strong case if its plasma
signal is too small. Keep the CPU feature controls available when the
device probe skips. Use scoped handle cleanup even on setup failures.

The unthresholded ADK fallback is a construction-only check. Its
documented CPU formula at zero field can give a nonfinite rate. Confirm
the live CPU handle without stepping it. Scale the synthetic 64-line
Raman bank by the per-particle Kerr coefficient so the finite-field
fallback can take a real step.

#### CUDA spatial stage and setup checks

Use resolved QDHT and rectangular free-space beams for both real and
complex scalar fields. Retain asymmetric probes, the envelope high
frequency half, joint 3D transforms, a nonsymmetric QDHT with unequal
scales and independent constant-operator controls. Compare Julia, CPU
and CUDA at launch, after a real step and at the target and final accepted
positions. Require the same input and strength for the feature control
and device trajectory. Merge reciprocal grid eligibility checks into
each grid's own case. Keep headless policy coverage.

After each valid and invalid FFI update force a fresh derivative on
the same field. Distinguish an unchanged buffer from a correct update
and verify the restored response against the original derivative.
Exercise null and zero size independently. Use an oversize finite
adaptive trial followed by automatic recovery. Preserve the separate
nonfinite rejection path with deterministic input and explicit checks
of its state, proposed time and recovery where supported.

Check the actual response handles again after constructing the control.
Compare the device adaptive interpolant at zmax with the CPU's reconstructed
fourth-order interpolant on the same adaptive run. The fifth-order CPU
extension may legitimately differ for a large interior step. Preserve
the independent accepted-state check and every public Julia save.

#### CUDA spatial plasma

Exercise He ADK and Ar PPT with separate Julia and native rate handles,
retaining reference and strong launches, fixed trajectories, free-space
adaptive solves, rejection, column isolation and the radial ADK-to-PPT
switch. Sample the physical waist, distinguish the plasma effect from
Kerr and compare both native paths to the pure Julia derivative and
output. Require the effect to exceed the applied tolerance. Share the
scalar ADK threshold check. Use zero Kerr for segmentation and failed
setter tests. Re-evaluate a nonzero field after a null handle or a NaN
time interval. Compare to the unchanged CPU reference and switch models
with a measurable change. For a joint real FFT invert the two complex
spatial axes first. Require the exact locations of active columns,
including an off-axis site without a reflected copy.

#### CUDA modal quadrature

Reuse the modal CPU fixtures for both grid kinds and one/two
polarizations, preserving the phase-asymmetric complex spectrum. Test
the node interface with supplied radii and angles, a short output
buffer, both radial boundaries, independent Julia point evaluation and
distinct interior contributions. Require increasing device transfer
counters over propagation. Confirm transfer from empty HE12 on the
device as well as the reference. Retain the upper-half-only spectrum,
automatic dispatch exclusions, harmonic choices, one vibration and
49 rotational lines. Compare the independent Raman signal with the
actual error using the same launch. Test automatic retry on the same
rejected stepper and the additional adaptive trajectory separately.

#### CUDA molecular spatial propagation

Use the same resolved molecular fixtures as CPU tests. Keep the two
carrier harmonic modes, envelope, radial and free layouts, separate
rotational and vibrational lines and the free 50-line combination.
Measure the contribution of the response separately from instantaneous
Kerr in Julia, CPU and CUDA. Preserve the physical trajectory checks
and direct asymmetric stages and add an automatic recovery on the
rejected resident steppers. Use identity projection and zero Kerr to
isolate one real and two complex QDHT columns. Keep the mismatched
grid/response rejection and plasma plus Raman exclusion in free space.

In the sampled radial He case, 3 mJ gives a 3.74e-7 plasma
effect. Keep it against a 1e-10 field bound, insist on a margin of
at least two orders of magnitude, and exercise 5 mJ above the 1e-6
trajectory floor. For modal Raman, enforce the independent Julia FFT
node result at 1e-4 for vibration and 2e-5 for rotation including
nonzero separation from Kerr. Keep the stricter same-method node
and trajectory limits.

#### CUDA mode-averaged Raman

Combine policy, solver and control runs per molecular family, retaining
both carrier harmonic choices, 49 and 50 lines, envelope vibration and
envelope silica. Verify automatic and disabled CPU dispatch even without
a device. Keep the automatic envelope Kerr threshold on hardware.
Check seven stages and six accepted states against the CPU reference
and compare the terminal state and target against independent Julia.
Allow the documented method difference for molecular FFT versus ADE.
Isolate silica with equal amplitude and no delayed polarization. Verify
recovery at the original large trial sizes and require active propagation
after recovery even if the first successful step overshoots the output.

### Rust fixture lifetime and build policy

Keep Rust test code behind `cfg(test)` and preserve production behavior.
Use a private, atomically created temporary directory with cleanup at
scope exit for build-policy, file-lock and HDF5 tests. Require positive
evidence of compiler invocation in the active case before using absence
of a marker for the disabled policy. Exercise the strict and automatic
paths with missing, stale and valid PTX and one absent marker at a time.
Check synchronization of generated C and Rust Raman limits. Test file
creation, preservation on reopening, lock and unlock, and an absent
parent under the owned directory.

Keep queue concurrency separate from in-process HDF5 tests. Require
proof that the two special subprocess invocations executed their bodies
and that each worker reports its own initial claim. Keep the parent
watchdog, independent processes, atomic marker publication and progress
checks before and after reopening, on fresh and resumed queues.
Distinguish optional CPU-only Cargo results from required HDF5 and CUDA
runs. A printed skip alone cannot establish real library coverage.

#### Rust HDF5 transfer and error checks

Exercise the same exported call without and with the injected close error.
Require each injection to be consumed and the next operation to work.
Bound raw reference reads by the size of their destination in memory.
Distinguish length and rank mismatches, empty transfers, field length,
coordinate length and dimension-product overflow. Require no output or
lock creation and preservation of prior contents on preflight failure.
Use explicit closes to surface failures. Preserve parallel independent
files, exact progress after reopening and fresh versus resumed queues.
Check documented null FFI sentinels without assuming successful
completion implies an index was valid or the queue still existed.

#### Combined CUDA Raman line checks

For the 50-line trajectory keep the independent FFT control. Compare
its initial response with the sum of the isolated one-line and 49-line
responses minus the common instantaneous term. Require both terms
separately to exceed the tolerance. Apply this relation only at the
shared launch, before nonlinear evolution couples the two effects.

### Rust numerical and dispatch tests

Consolidate equivalent scalar boundary probes in the owning modules.
Use analytic values for log-linear PPT, exact zero and adjacent-float
cutoffs, both field signs, clamp and strict behavior, and the reduced
ADK formula including cycle averaging. Keep nonuniform interpolation
and strict no-panic sweeps. Compare the two Sellmeier derivatives
against centered differences of the index on a well-resolved grid
and differentiate the slope at physical scale. Retain the independent
hand calculation. Check Chebyshev away from the midpoint and at both
ends, and four-node Gauss quadrature through degree seven in both
directions. Bound the QDHT round trip at the observed accuracy of the
approximate Bessel functions. Check complex projection independently
of the round trip. Check Bessel values against Julia at series,
asymptotic and Miller branch inputs.

Give simple ODE tests distinct roles. Verify decay of distinct complex
components over two steps including the number of derivative evaluations
and reuse of the last stage. Require reset and causal onset for a delayed
Raman pulse. Compare active amplitudes with well-scaled analytic or
scalar controls. Preserve the separate coefficient and manufactured
solution tests.

Isolate environment selection in fresh child processes with exact test
selection and proof of execution. Check the complete hardware preference
mapping and fallback and validate device identity. Restrict optional
skips to missing context. Require direct device results or test-only
observation of actual GPU branch success in the presence of automatic
fallback. Exercise nontrivial complex real and imaginary data and proper
buffer sizes. Keep device evidence separate from portable coverage.

#### Spatial rotational cost and independence

The CPU resident stepper calls `TimeDomainRamanSolver::solve`. After
process-wide CUDA initialization it can use the same device for a
single series, one call per column. Its agreement with the CUDA resident
stepper verifies different field layouts and dispatch paths. It cannot
by itself establish an independent molecular result. Keep the pure
Julia FFT as the independent reference, plus the CPU-only gate. Keep
the original direct stage comparisons for every combination. Use a
single accepted CUDA versus Julia step and a Kerr-only step for rotation
and the 50-line case. The unchanged full vibrational trajectories cover
multi-step integration. Avoid an additional step solely to interpolate
back to a known accepted endpoint.

For natural splines check nonuniform knots against an independent
piecewise polynomial and explicit continuation outside the domain.
Check the Hermite interpolation of the Julia data on both a uniform
grid and a stretched grid at matching fractions. Test SIMD scalar
activity even on a host lacking the optional instructions. Include
the exact small-step boundary in the forcing-integral check and
all available times in the undamped analytic trajectory.

#### Rust device setup, ownership and failures

Share one device probe that activates the current test thread. Run PPT
and Raman kernels directly in their owning modules in addition to
checking their public dispatch. Read both QDHT output buffers back
from the device. Check automatic dispatch and the FFI path codes
against the supported hardware preference order. For CPU builds require
the early diagnostic before GPU initialization. For CUDA builds require
real PTX and make strict initialization failures fatal.

Use thread-local, one-shot setup failures so unrelated parallel tests
cannot observe a fault. Exercise allocation, copy and second-plan
failures with a replacement response different from the original.
Require nonzero derivatives, a recomputation after every failure and
a successful, observable change afterwards. Bound invalid transfer
tests by real allocations and check sentinels and original state.
Require finite individual scan outputs and correct block carries.
Activate cuFFT and check a control plan before testing teardown.

Observe the free-space plan identifier and cuFFT destroy result with
a test-only, per-thread hook. A second destroy on a stale integer can
race with handle reuse elsewhere in the test process. Require the actual
destroy call and a successful return without issuing that second call.

Keep the 1e-10 rejected-trial error and step-size limits for radial
envelope Raman. On acceptance the embedded error amplifies subtraction
noise. The observed relative difference in the small estimate was
2.58e-9 for fields 2.85e-11 apart. Bound this one retry estimate at
1e-8 and its field at 1e-9. Require a new CPU replay at exactly the
accepted device distance to agree with the GPU field to 1e-12.

#### Rust batch FFI checks

Use one Zeisberger table over the four mode codes and three loss
settings. Retain the synthetic EH case. Exercise the first J1 root
for TE and TM and use a common root to separate the HE/EH signs.
Check nonuniform complex material arrays, exact suppression of loss,
known ratios for purely real inputs and Julia scalar reference values.
For Marcatili, distinguish the full square-root branch via its squared
index and compare the reduced model to the documented expression for
the supplied waveguide term. This does not decide how that term should
be generated. Remove duplicate loss-off evaluation. For QDHT use a
nonsymmetric matrix, unequal gains, real and complex arrays, scratch
growth and invalid argument sentinels for all four calls. Check the
result under each requested mode. A requested BLAS mode alone cannot
prove library resolution. Keep the independent Julia dispatch tests.

#### FFTW and portable transform tests

Retain the exact split/interleaved comparisons and large 2048 × 64 × 64
single and four-thread real/complex tests. Replace timing as a proxy
for configuration with a test-only thread-local observation of the FFTW
planner setting while the plan is constructed under the planner lock.
Check restoration afterwards. Exercise both an explicitly supplied
thread-capable library and the available system fallback. An explicit
path must load successfully. Configuration does not measure worker
utilization. Keep benchmarks separate.

Check one-dimensional spectra directly against the portable tests'
quadratic DFT reference before checking inverse normalization. Exercise
odd and even sizes. Compare all real and complex three-dimensional bins
with Julia's column-major reference. Poison destination buffers on reuse
so partial writes and stale results fail. In the portable parallel test
use an explicit worker pool, assign distinct scratch to concurrent calls,
compare with serial transforms and exercise repeated use on different
inputs. Preserve the input, endpoint, normalization and scratch checks.

#### Portable nonlinear and owned resident tests

Keep the four portable simulation cases. Supply direct Fourier references
for Kerr harmonics and causal Raman, drive a nonzero history then zero,
and compare Hilbert intensity at several phases including the highest
positive bin strictly below Nyquist. Follow [§9.3](#93-correct-analytic-signal-and-real-oversampling-edge-bins)
for the even Nyquist and odd top bin. The older CPU implementation
drops both, so keep the isolated failing edge probes in the audit log
pending a product fix. Check the correct convention directly in the
standalone Python and Julia tests. For real modal
workers, separate Raman from Kerr with the same points and confirm the
pool actually has four threads. Check both real and envelope output on
changing point order. Poison reusable work arrays where a stale entry
could pass.

For the owned resident facade compare ADK and PPT with a matched
plasma-off control before and after moving the simulation. Check that the
borrowed pointer targets the owned object and that an accepted step
updates the field. Verify the two filter windows independently with a
direct DFT, including a complex envelope, and reject invalid controls
without changing the field or caller storage. Use cubic Hermite basis
functions on each nonuniform PPT interval, test both field signs and
the clamping boundaries. Require distinct validation errors and positive
controls for malformed rate data and plasma configuration.

#### Native CPU ABI guard tests

Remove the test-only shortcut around the mode-average FFT plan checks.
Use the portable plans with four complex bins and real lengths 6/8 or
envelope lengths 4/8, or the actual unconfigured CPU constructor when
checking missing plans. Give invalid calls valid unrelated arguments.
In particular use real rate objects for wrong-order plasma checks,
envelope setup for sample validation and both signs of length mismatch
within allocated storage. Use a test owner that frees every raw simulation
on assertion failure. Require unchanged caller sentinels and resident
data, valid boundary indices and a successful retry after one injected
panic. Merge the isolated overlength setter and null-free tests into the
lifecycle tests. Combine the two plasma tests while preserving null checks
before and after setup and both rate families. Cover the omitted null
handles for dense stages, QDHT policy, sampled Raman and modal diagnostics.
Use tables for independent pointer omissions and common mode-average
parameters, radial and scalar noise, gradients and modal geometry. Keep
actual transform and cubature success checks in the Julia groups.

#### Standalone installed fixtures and numerical comparisons

Use a shared test helper to require identical, nonempty shapes and
finite operands before a relative comparison. Scale by reference
magnitude before the L2 reduction. Reject mismatched zeros and
nonfinite errors explicitly, including inside maxima and feature
controls. Keep fixture paths outside the installed package. Skip only
when the corresponding reference variable is absent in a developer
run. A configured missing or empty family must fail, and the required
release check continues to reject every skip. Retain a consumer-local
session cache for expensive PPT data and per-test scratch for cache
mutation, exception and ownership checks.

For FFT validation keep all existing parity lengths. Check mixed
frequencies, Nyquist handling, padded convolution and actual objects
passed to the binding. Test imports in an isolated interpreter.
Validate all five exported grids against their explicit identities.
For preconditioned solvers preserve analytic and independent Julia
trajectories, assert saved positions, dispatch and rejected-step
semantics, distinguish dense orders by refinement and exercise both
callback and filter ownership, errors and cleanup without requiring
unrelated Julia fixtures. Use one intentional repetition error
fixture for the corresponding filtered adaptive variable-linear run.

#### Standalone molecular responses, pulse inputs and saved results

Pin the exported gas, branch, density and exception combinations.
Treat an intentionally empty oscillator table as a separate contract
with zero rows and a zero response. For active oscillators keep
componentwise checks as well as the aggregate error. Verify the
analytic-signal endpoints, ordering and gain with independent inputs,
including a phase winding through multiple periods. For complex inputs,
follow the [source-order refinement](PYTHON_NATIVE_PLAN.md#rich-pulse-inputs-and-custom-input-propagators-2026-09-09)
and Julia DataField. Check distinct explicit phase references for
ascending and shuffled complex inputs. A supplied phase column instead
moves with its frequency and intensity under permutations. Compare the requested
RHS and solver backend for each launch. Use a relative energy tolerance
with no absolute floor at picojoule scales.

Read each file format independently against the complete in-memory
payload and reconstruct the entire field with NumPy. Always exercise
NPZ even if the optional HDF5 package is missing. Distinguish a missing
extra from its own missing dependency. Change metadata between writes
to prove replacement and check byte preservation after each specific
serialization error.

#### Standalone scalar propagation and resident lifecycle

Share the split real/imaginary column reader with an explicit even
column requirement, the GNLSE input and the constant-mode backend
checks. Distinguish requested, actual and automatic dispatch with
field dimensions, accepted positions and evaluator metadata. Retain
the Julia fixed and adaptive references. Derive power loss in dB/m
independently of the computed operator. Require nonzero signals in
the silica normalization and Kerr controls, causal convolution and
reconstruction across both grid resolutions.

Use one private-binding driver for the two resident families. Keep
their independent physical inputs, callbacks and analytic solutions
separate. Exercise both dense orders throughout, including restart
and limit errors. Check each accepted-position sequence and local
refinement against a small absolute error bound as well as decreasing
error. Validate configuration and caller ownership with fresh positive
runs after deliberate errors and with a full-length Raman response for
time-step checks. Keep the step-size bounds different from the initial
step when testing first-step behavior.

#### Standalone material and mode references

Keep the Julia and Python CoolProp versions pinned. Check grid identities,
individual thermodynamic states and optical samples alongside norm
agreement, including aliases, zeros, pressure inversion and returned
buffer isolation. Verify shape and coordinates of exported mode data.
Check radius, normalization and area at all three longitudinal points.
Keep independent spatial quadrature, scalar mode loss and cutoff, and
the high-order derivative comparison on common sample coordinates.
Require a relative comparison with zero absolute floor for the analytic
vacuum group delay. Separate radius, gas and cladding sensitivity and
verify actual values when a callback mutates its private frequency grid.

#### Standalone constant capillaries and plasma

Use one driver for envelope, carrier, plasma and molecular Raman
capillary references. Keep the case lists and control assertions in
their respective test modules. Require each expected file by case
identity, including public save axes and active responses. Compare
the real (loss) operator separately. For the two material families,
recover the frame slope from β plus the imaginary operator at the
extreme selected frequencies. Normalize the imaginary operator
residual to the raw β scale, since frame removal causes cancellation.
Keep identical input spectra and operators for the 1e-13 short interval
and independently constructed complete fields at 1e-6. Both evaluators
must use the short model including its window. Preserve each backend,
model, grid and extrapolation variant.

Keep plasma rate, fraction, current and conditioned polarization
checks once per physical setup where these are Python-only. Retain
both RHS and trajectory checks. Test callable isolation, analytic
depletion for constant rates, physical zeros, ADK option sensitivity
and the nonuniform PPT clamps separately. Verify the automatic model
when the keyword is omitted and each supported explicit selection.
Require valid persisted metadata and arrays plus a changed signal for
active plasma. Verify actual fallback evaluation and deterministic
recovery after invalid private calls. Adaptive counts are descriptive
between Julia and Python where rejection histories diverge.

#### Standalone ADK and PPT tables

Pin the material, option, field and explicit-zero identities for all
sweeps. Test adjacent field values around the ADK threshold and require
subnormal as well as resolved controls. Share constant checks and move
the invalid unit check out of unrelated bad setups. Preserve the
100-digit hydrogen reference. For PPT, check atomic-unit conversion,
barrier field, convergence tolerance sensitivity, the exact origin and
both sides of the special function switch. Keep direct rates, table
construction, independent refinement and seeded interpolation distinct.

Separate mutable cache tests and occupancy callbacks. Prove that the
corrupted sample actually changed, check repaired arrays and a subsequent
hit, preserve both writers and a bounded synchronization point. Scope
injected failures to the package module. Require the specified eight
publication attempts, exact delay sequence, last exception and unchanged
original bytes. Keep unrelated errors immediate and use isolated scratch
for all cache and table validation.

#### Standalone gradients and scalar mixtures

Retain both Julia profile exporters, the mixture exporter and distinct
case lists. Check all four physical positions with their scalar or
multi-species layouts and expected Raman terms. When substituting
identical optical inputs, check the actual frequency, order and position
passed by the operator. Require the sequence of operator samples for
the single-interval solve, including repeated positions. Verify fixed
accepted positions and use adaptive counts for diagnostics. Run the
fine mixed-plasma gradient trajectory once in the dedicated refinement
case, with coarse and intermediate controls and the default path. Keep
the [existing acceptance rule](PYTHON_NATIVE_PLAN.md#scalar-gas-and-response-mixtures-2026-09-11).

Confirm that material batching is enabled only on data-defined variable
modes. Exercise multiple pressure positions in the physical interval,
force the scalar reference to bypass both conveniences, and check
callback ordering, failure propagation and cache ownership independently.
Keep profile probes separate from the callback trace of each solve.
Enforce the two loss clamps, active gradients, exact vacuum signal
boundaries and exception lifetimes.

#### Modal geometry, reference fixtures and transport review

Use the [spatial gate](TESTING.md#modal-geometry-and-global-quadrature-gate),
[modal gate](TESTING.md#modal-propagation-gate),
[callback gate](TESTING.md#general-nonlinear-response-callback-gate) and
[point gate](TESTING.md#safe-native-modal-point-gate) together. Keep
the three Julia exporters independent. Require expected fixture names,
components and dimensions, finite two-column complex vectors in Julia
order, physical controls that change the target and zero controls
where expected. Compare global quadrature errors, tolerances and
evaluation limits, from pilot through refinement. Separate normalization
by direct integration from generic and analytical mode delegation.
Include analytic complex integrals and actual collection of short-lived
objects. Check exact domain boundaries, invalid inputs and serial
ownership of point and field arrays.

Move shared fixture code out of collected modules. Replay every recorded
linear sample, including repeated positions, and check solve endpoints
and backend metadata. Supply the actual position and coordinate system
to the common fixed-node rule. Preserve independent references for
pointwise kernels, plasma cancellation, quadrature, fixed-step dense
output and full transport. Use true public defaults in default cases.
Share mathematically identical setup and fixed controls only where the
separate case still checks its distinguishing settings. Exercise scalar
average native kernels directly, keeping both public solver backends.
Require retained arrays to survive subsequent calls, errors and teardown,
and verify reuse, bounds and original callback exception identity.

In the expensive full-plasma case the public automatic point fallback
and explicit Python engine run identical fixed controls at the default
spatial tolerance. Compare the default Python solve already required by
the main case with the refined automatic solve. Keep a direct check of
automatic fallback, the two GK21 budgets and the independent GK15 result.
Use separate automatic pairs for the full-envelope and real-Raman cases,
where Rust node evaluation differs. For radial overflow, assert rejection
through the consuming integrator and the weighted binding and verify
same-handle recovery, without enshrining the raw private discrepancy.

#### Installed examples, tooling and documentation checks

Identify the fixture families from literal `oracle_root` calls in the
tests. Compare with the actual exporters and example inventory, including
duplicates. Separate installation, runtime isolation and numerical
evidence. On an ordinary example failure retain the output, execute the
remaining examples and fail the full run with the original cause and a
list of failing files. Reject optimized Python that would discard example
assertions. Verify the launcher with independent files that fail before
and after a passing example. Preserve isolation mechanisms and avoid any
host firewall changes.

Keep the 17 runnable examples focused on their advertised behavior.
Verify public defaults and path selection, isolate material and nonlinear
changes, and use reference inputs that distinguish a missing effect.
Check the central field, axis and file contents before interpreting a
plot, norm or timing. Run documentation examples as executable checks
including module docstrings excluded by the default page selection.
Use explicit documented names, stable numeric expectations and scoped
setup. Keep all local checks independent from publishing.

#### Example outputs and benchmark safeguards

Treat the two Julia-backed Python demos as executable examples. Use
deterministic pulses and verify actual complex fields, longitudinal
samples and changes before saving. Check both archives in an isolated
working directory. Keep these workloads separate from the small wrapper
integrations. Run locally with the checkout and require native dispatch.

For correctness checks embedded in timing scripts, validate the real
workload, selected backend, interval, signal and finite results outside
the timed region. Reject incomplete trials and stale stepper metadata.
For the paired public solve, compare every pair and report the largest
field error. For fixed-step timing check progress and the final field
independently of the duration. Leave the timing definition and thresholds
unchanged. The historical matrix, frozen baseline and optimization
recommendations remain intact. Review fixture admission, reporting,
release checks and standalone diagnostics separately from live unit
tests. Use focused numerical calls, existing records and negative
controls for those checks. Timing-only loops do not count as new
regression tests.

#### Auxiliary numerical admission and reference generation

Keep the three Marcatili symbolic cases as the independent generator
for `test_capillary.jl`. Use the standard library value of π and check
the generated numbers at the Julia limits. Preserve the extra reduced
orders as diagnostics.

The historical performance reports describe a frozen checkout. Keep
their files and historical exclusions. For new fixture checks require
one accepted fixed step with elapsed distance, matching nonzero fields
and equal terminal intervals. Respect existing single-step limits.
Use 1e-6 as the upper bound on the solve tolerance, tightening below
the measured feature-off difference for smaller signals. Distinguish
selection of the full representation and vector coupling from genuinely
different physics. Keep pressure, noise, mixture, plasma, taper and
Raman controls. Report failures and unavailable baselines per workload
and size. A runner exit without these measurements is insufficient.

Consolidate the five raw field readers and norm calculations. Require
finite complete complex samples, matching length, a nonzero oracle
and scale-safe relative error. Check fixture identity, size, CPU,
limits, effect, timing and retained sample identity before accepting or
resuming a result. Reject malformed and duplicate evidence. Exercise
rejected samples, a zero reference, extreme scales, missing diagnostics,
timeouts, stale fields and successful reports with portable tooling tests.
Keep discovery under the existing test tooling and include the new cases
in the CI policy check. Do not replace any frozen result during local
verification.

#### Auxiliary worker and reporting checks

The Apple diagnostic must count invocations independently of scan
indices. Write a unique marker containing index, value and thread
count for every callback and verify the multiset plus cleanup.
Check the one, two and four thread cases separately, including the
actual choice of serial or threaded scratch, every output and callback
count. Exercise the portable parts locally. Keep platform attribution
specific to the executing host.

Validate the recorded inventory against the measured shape identities.
Require a one-to-one mapping of timing cells to Julia and Rust, plus
upstream when selected, and a complete set of successful numerical
comparisons. Check finite positive durations, sample count and stability
before admitting an aggregate. Keep failed and unconverged reports
available as diagnostics. Preserve the existing reporting threshold.

#### Current noise controls in the performance fixtures

Record the frozen noise provenance separately. Current timing and
correctness runs use identical, seeded input noise in both projects.
Request `:input` explicitly for mode averages because the older upstream
checkout assigns a different model to `true`. For radial grids add
`generate_noise_field` to the launch spectrum once, in exactly the
shape returned by setup. Preserve the clean initial spectrum in the
feature-off run and require the effect to survive the solve. Keep the
withdrawn nonlinear-source rejection in the dedicated Julia tests.
Preserve the existing seed, grid dimensions and historical reports.

#### Envelope resolution and current benchmark evidence

Keep the observed coarse nitrogen envelope vibration check. The
Julia convolution and resident damped oscillator use different time
discretizations. Resolve the same physical window with eight times as
many temporal samples for the response, preserving the input spectrum,
field size, propagation step, gas and Kerr control. Require the
discrepancy to decrease and to pass the general 1e-6 trajectory limit.
Do not change the coarse workload or promote it into timing results.

Reserve historical admission records for analysis. A fresh timing run
must use a size-matched current gate, including the formula for its
feature-dependent limit. Keep working results outside the frozen
directory by default. Compare the reported field length to the approved
workload, check native, Julia and reference process identity, require
step progress, and distinguish accepted and rejected trials. Use a pure
Julia baseline for the atmospheric and capillary fixtures, including
rate construction. Keep the public calls identical in both projects.
Validate all saved positions, shapes, signal and dispatch after timing.
The public and upstream probes must preserve numerical disagreements
as diagnostics. A one-sample check establishes no speed result.

The first exact-centre resolution probe reached the EnvGrid crop
boundary at a power of two. This can introduce a second block of coarse
spectral bins. Require the original frequencies and spectrum on both
sides of the FFT wrap, allow zero padding only, and account for the
unscaled forward FFT with the number of samples. Compare the full
norm too, so energy outside the matched bins cannot go unnoticed.
Retain the original coarse case unchanged.

#### Standalone performance validation

Exercise all 11 declared smoke workloads without publishing timings.
Preserve the [snapshot protocol](PYTHON_NATIVE_PLAN.md#post-repair-python-performance-snapshot--implementation-design)
and the original records. Require positive accepted steps and the
expected public and matched path on each iteration. Reset stale Julia
stepper state. Verify scalar, gradient, modal and callback metadata
against their respective execution rules, including actual modal
projection and a nonzero callback count. Restore file handles on exit.
Read back the central HDF5 arrays after the timed region in both workers.

Treat corrupted hashes, shapes, dtypes, payload length, nonfinite
values, a zero denominator and incomplete numerical evidence as
invalid. Scale the relative norm before accumulation. Reuse numerical
acceptance rules when rendering a report. Stable times alone cannot
admit comparisons without the feature control, trajectory errors,
complete axis and operator checks, same-input RHS evidence and
callback equivalence where applicable. Require explicit non-smoke
status and at least one comparison. Keep failed and excluded paths
visible. Verify synthetic guard failures independently of the actual
smoke operations.

#### Criterion correctness probes

Retain the six microbenchmarks and their sizes as diagnostics. In
Criterion test mode, check a representative result for every size.
For diffraction require a nontrivial transform and the inverse round
trip. Check the polynomial and both derivatives, the constant-drive
damped-oscillator response and an accepted exponential-decay step.
Exercise the Dormand–Prince reuse path with a consistent starting
state for each timed sample. Preserve both memory layouts and both
convolution paths, comparing their results before timing. Reuse the
same zero-padded physical input on every transform and use separate
inverse output storage to prevent recursive unnormalized convolution.
Keep reference calculations and preparation outside timing, make the
measured work observable, and do not treat the checks as timing data.

The QDHT bench creates the standalone Rust matrix. A trial universal
round-trip bound of 1e-3 on the complex test signal is too small for
the 63-point, two-term asymptotic Bessel construction. Compare each
row at 1e-12 and retain the recovered signal check with measured
limits of 1.2e-3 at 63 and 1e-3 at 255 and 1023. A separate SciPy
calculation with converged zeros and functions distinguishes the
matrix approximation from the transform. The production Julia route
supplies its own matrix and keeps its existing numerical gate.

#### Local checkpoints and upstream comparison outcomes

Keep the frozen host, shape and timing records intact. Default new
baseline and Apple diagnostic output to the same ignored working
directory as the current correctness gates. A capture on a different
or dirty revision must preserve its reasons and fail. Cover Julia and
Rust runtime sources, package lockfiles, the upstream project inputs
and build configuration. A missing working-tree query cannot certify
a clean source tree.

For the upstream probe, require each requested and eligible fixture
to produce an equivalent raw terminal state. A timeout, missing tool,
incorrect field or unavailable equivalent must leave a diagnostic
record and a nonzero exit. On resume, recompute comparisons from the
paired fields in the same project and size before reusing successful
entries. Repeat missing or failed pairs. Refuse duplicate selection,
duplicate checkpoint records and a changed project. Keep expected
historical differences visible in the audit log.

Exercise corrupt type tags as well as numerical boundaries. JSON true
must not count as a thread, dimension, or schema version. Validate the
shape inventory independently, keep the historical analysis readable,
and run the strengthened checks against both fresh and archived data.

#### Apple diagnostic evidence

Keep the architecture check separate from the numerical contract.
Retain the scan record so acceptance can require each index exactly
once, one thread per worker and cleanup independently of the summary.
For all three modal runs verify the thread count, actual threading state,
65 points, exact result and finite positive duration. Compare per-thread
and cross-build summaries with the underlying rows. Exercise real
workers and both build modes in a temporary Linux copy to test the
protocol without replacing the active release library. Only a native
Apple Silicon run supplies platform evidence.

#### Manual example runner

Keep the optional full demonstrations separate from the ten shortened
physics checks. The manual walker under `examples/low_level_interface`
starts at the examples root and includes its own file. Exclude the
runner by identity, order both trees deterministically and reject an
empty selection. Run each complete script in a new Julia process with
the active project and estimate planning. Stage its source and adjacent
data under a temporary directory to isolate relative HDF5 paths and
scan output based on `@__DIR__`. Preserve filenames and report every
failure after the batch. Propagate interrupts. Keep the demos' own
imports, plotting and simulation settings intact.

Exercise discovery, parsing, success, late failure, recovery, original
inputs and cleanup in the existing examples item. Include a real
subprocess boundary in local validation. PyPlot and the optional
example packages remain requirements of the demonstrations that use
them. The scheduled physics checks stay headless.

#### Direct PPT example and the two visual comparisons

For the oxygen comparison specify zero polarisability difference as
`Δα=0.0`, the intended zero Stark shift. Preserve the raw API default
failure as a separate library issue. Verify the explicit constructor,
positive rates, zero correction and analytic cycle-average factor.

Turn the PPT demonstration's convergence and auxiliary-function plots
into quantitative checks under the existing physics item. Integrate
the defining expression with QuadGK after substituting s = x − y and
v = s(2x − s). Integrating v^|m| exp(−v) avoids subtracting large,
nearly equal squares or constructing an exponentially large intermediate.
Include zero, both sides of x = 26 and the far end of the plot. Check
both signs and the m = 0 Dawson branch. The sum tolerance limits the
last increment. Verify reduction in actual error over all six settings
against a separate tighter calculation at five sampled intensities.
Retain the high-intensity endpoint where the relative tail at 1e-6
is still about 0.0042.

#### Recorded backend status and sample pairing

A report may publish paired ratios only for complete verified workloads.
Recheck per-sample backend identity and progress with the same rules
as the live comparison. Verify equal sample counts, trajectory
evidence and actual stepper selection. Reject an unexpected failed
or unavailable backend even when all other paths are stable.

Keep two documented exceptions explicit. The current Julia-native
request is ineligible for `capillary-gradient`. Verify the measured
Julia fallback and absence of timed Rust samples. The ten archived
Phase B snapshots use one identifiable harness version. Preserve its
SciPy modal metadata and two declared ADE exclusions only for that
version, with the recorded exclusion list, applicable grid and failed
field check. Current unexcluded comparisons require all paths. Re-render
all ten archives with no changes to the stored evidence.

#### Parallel build policy fixtures

The release gate exposed `ETXTBSY` in the positive control for the
disabled-compiler policy. A fresh script in a distinct directory can
still be busy when another thread spawns a process while the script is
open for writing. Unix can retain the inherited descriptor until exec.
Keep the different data directories and the real subprocess checks.
Serialize just the three build-policy tests that can spawn a process
in this test binary. Hold the same lock from before script creation
through the last invocation, including the missing-executable check.
Require a new invocation marker for the fallback after strict mode.
Do not retry failed launches, change the build policy or reduce
parallelism elsewhere. Stress the original and corrected test binary
with multiple harness threads and repeat the normal package gates.

#### Measurement identities in comparison reports

Both standalone workers set complete time to setup plus solve time.
Require those three raw values to agree after serialization and check
the four component durations as finite positive numbers before
accepting a sample. Test true mixed with numeric times before NumPy
can turn it into one second. Validate workload names against
`cases.toml`. Treat an invalid time as a diagnostic, include any
valid observations, and withhold speed comparisons. A deliberately
unstable fixture must still satisfy the time sum so its variance is
the reason for rejection. Keep both historical exception cases and
verify that the 470 archived samples retain their previous outcomes.

#### Rust fixture cleanup and final source checks

Keep the production code and all numerical tolerances unchanged when
checking the Rust targets. Use the launched worker's string directly
and pass parity to the queue independently of the expected HDF5 status
array. Construct the Gaussian from the actual QDHT grid and require the
correct number of input samples before a zipped row check. Enumerate
every analytic-signal sample for the pointwise comparison. Shorten only
trailing zeros in quadrature literals with identical Float64 values.
Verify both formatting targets and identify any remaining Clippy
diagnostics in tests separately from existing library diagnostics.
Since Rust tests live in hashed source files, regenerate the wheel
and Julia reference manifests after corrections.

#### Aggregating CPU timing files

The frozen analysis contains a single row per measurement, size,
thread count and fixture. A duplicate input or partially overlapping
matrix can otherwise increase a workload's weight in the reported
geometric mean. Check these four dimensions before accepting a
row, independent of the input path. Exercise the real aggregation
with distinct and overlapping files. A rejected analysis must leave
the previous report intact.

If a comparison names the last timed field as its source, require
the reported error to match the retained batch error. Keep the
separate fresh-step gate for repeated RHS microbenchmarks. Allow
older reports lacking both source and batch fields. Preserve the
frozen input files, original limits and all 748 qualified rows.

#### Verifying installation test setup

Continue to check the supported host triples and CPU prebuilt policy
independently. Exercise the consumer as well. Load the real build
script in a temporary package with no crate, so loading it cannot
compile or fetch a library. Supply a local release directory via
`base_url`. Use distinct known byte strings, independently computed
checksums and a previously installed sentinel. Verify canonical
precedence, the v1.0.0 legacy boundary, failure without replacement
when the advertised checksum is wrong, and rejection in a checkout
or linked worktree even when the binary would have been valid.
Keep the tests offline, isolate the build settings and remove all
temporary files. Retain direct policy tests on unsupported hosts.

Correct the compiler advice for running these tests from source.
The locked test graph includes Criterion 0.8.2 (Rust 1.86). Current
source uses `is_multiple_of` and Rust 2024 let chains, which require
at least 1.87 and 1.88 respectively. Recommend the current stable
toolchain and distinguish the known language requirement from the
toolchain actually tested. Change only the diagnostic text in
`deps/build.jl`. Preserve installer behavior, dependency versions,
build flags and the library in the checkout.

#### Match CPU tests to the measured fixture dimensions

Use the recorded `results/fixture-shapes.jsonl` as an independent
reference for new correctness checkpoints and timed fields. Two reports
can agree on an incorrect field length or on exchanged free-space
axes. Check each input and output against its own fixture and size,
including time samples and spectral lengths. Keep separate handling
for the public benchmark and the old version 1 reports. Validate the
reference rows against the real and envelope Fourier conventions and
the transverse axes of each workload. Rebuild the shape inventory to
a scratch file and compare all 147 keys and dimensions to the original.
Never overwrite the frozen rows, executable fixtures or results.

Correct the free-space Ny/Nx descriptions and general-order mode
counts to describe what the constructors and measurements already
use. Preserve the old nominal labels in the audit log. The nominal
Nt entry describes a size class. Time windows and wavelength bounds
determine the actual FFT length. Test a plausible wrong length, an
axis swap with unchanged product, inconsistent time and spectral
metadata and a damaged reused checkpoint. Give the unit controls
real fixture dimensions, including the retained upstream pair. Apply
the new checks to the retained successful evidence before accepting it.

Use `describe_fixtures.jl` as the independent producer. Prevent an
output path aliased to the frozen file from truncating it. Reject
unknown sizes and repeated requests before opening the stream. A
resume marker is only a progress hint. Add an optional `--observed`
input to `validate_inventory.py` to check a complete fresh stream against
the reference by identity, independent of row order. Test a physically
consistent but different time grid so structural validation alone
cannot pass as reproduction.

#### Mixture example density diagnostic

The low-level mixture splits 5 bar of argon into two independent
2.5 bar contributions. Keep each contribution in the solver output.
For the example's overview plot, give `Plotting.stats` one total
number density per accepted step and the original transform metadata.
Perform the reduction on a copy. Check the values against the partial
pressure equation of state, verify the raw rows survive plotting and
exercise unequal contributions to discriminate the axis and the sum.
Run the full script including all figures with an offscreen backend.
The general handling of species axes by the plotting extension is
a separate product issue.

#### Independent modal launch check

For the scalar and general-order carrier fixtures in
`test/performance_audit/diagnose_modal_cubature.py`, test whether
differences at the first nonlinear evaluation are consistent with
spatial projection. Both inputs excite only the first mode. At launch
the instantaneous cubic response separates into one temporal vector
and spatial coefficients. For an HE family of angular order n, the
radial factor of mode j on the unit interval is
`f_j(r) = J_(n-1)(u_j r) / abs(J_n(u_j))`, with `u_j` the jth positive
zero of `J_(n-1)`. The required ratio to mode 1 is the integral of
`r f_1^3 f_j` divided by the integral of `r f_1^4`. Common constants
and the angular average cancel. Check this against the retained complex
columns using independently converged quadrature. Compare both backends
at all four budgets. Also inspect the temporal vector separately.
The ratio check cannot determine an overall gain and does not change
the existing step or solve limits.

Record the normalized coefficients for two, four and eight modes in
the diagnostic. Generate them independently with Bessel zeros, adaptive
integration and two Gauss–Legendre orders, then verify every coefficient
with Julia's QuadGK. This preserves a standard-library-only comparison
of saved fields. Test a shared missing projection, a single-sided gain,
the two mode families, the complex column order and a missing first
mode. Keep the observed metric separate from the correctness gate.
Use a local Clenshaw–Curtis replay with accurate and two-term Bessel
values to distinguish spatial approximation from stopping policy.

#### Tooling imports and offline dependency selection

The system Python 3.12 installation provides `packaging` but no pip.
Use its public interfaces when present. Keep compatibility with the
pip-only build interpreters by falling back to their vendored copy
only when the top-level package is missing. The real download command
still requires pip. A broken installed package must fail visibly.

Exercise `glibc228_release.dependencies` past the mocked download.
Use small local wheel archives and independent published digests and
lengths. Control the target interpreter and dependency markers even
when the running Python version differs. Check top-level, optional
and transitive dependencies, tags, `Requires-Python` and the ELF version
limit. Negative cases must leave no verified provenance. Keep the
interpreter-selection and download-command assertions.

Several test modules prepend sibling tool directories to `sys.path`,
sometimes indirectly through a CLI module. Limit those changes to
import time. Verify fresh imports, mixed order and isolated script
execution before counting results from the combined suite. Keep
the production commands usable from the repository root.

In the dependency test distinguish the normalized filename, installed
metadata and selected requirement. Reject two candidate wheels for
one distribution, conflicting or missing name/version headers and a
mismatch between those headers and the candidate filename. Compare
normalized distribution names and PEP 440 versions. The test fixtures
use in-memory example archives and mocked transport and ELF inspection.
They never contact a package index or run an installer.

#### Rendered manual links

Run the document build through rendering only, in a local destination.
The raw Markdown link check cannot establish how Documenter resolves
a heading. Follow local links and asset references from the generated
HTML and check fragments against the actual destination IDs.
`siteinfo.js` and the parent `versions.js` are generated on deployment.
Account for those two script references separately on every page and
leave all other targets subject to the check. Use relative source pages
for cross-page destinations and named Documenter references for section
links that must keep working across changes in generated capitalization.
Keep the external network and deployment out of the test.

#### Full radial example and figure rendering

The optional headless run of `freespace/radial_hcf.jl` reaches the
colormap only after a complete solve and five plots. Verify the
PyPlot extension's actual keyword arguments and defaults. Correct the
documentation and keep the requested 512 entries and ten control
points. Check the sample used for zero time in each radial example
against its actual grid. Match the displayed radius to the domain
and order the log intensity limits from low to high.

Exercise the full plotting path in a fresh process. A deferred error
raised by the canvas must be reflected in the batch result. Keep PyPlot
optional. When the extension is present, draw each remaining figure
after the script finishes, without a GUI requirement for headless tests.
Keep nonplotting examples and tests independent of PyPlot. Include a
failing draw control, a working draw and a plain script. Use a real
headless canvas to check the center-time panels, colormap and limits.
Preserve the original propagation parameters and working-directory
isolation. Repeat source-dependent validation after the docstring change.

#### Reconciling the review register

Keep detailed reasoning in the dated audit log and publish the runner
identities as small, separate tab-delimited tables. A case is a Julia
test item, Rust test binary entry or collected Python node including its
parameter ID. Keep Julia sets and Python subtests attached to the parent.
Use the same case key through discovery, multiple validation modes and
the final comparison. Preserve repeated nested names by occurrence.
Retain both directions of coverage transfer through a table of earlier
and current identifiers. A split or consolidation can have several rows.

Reconcile the tables against the pre-audit listings, current declarations,
actual runner reports and all result files. Check for missing, duplicate
and unrecognized identities. Attach a review reference to each case.
Require evidence for every skipped branch in the hardware or threaded
configuration it needs. Count the HDF5 worker as a discovered helper and
verify its parent actually launches children. Show unsupported numerical
comparisons, failed limits and manual examples separately. Never infer a
speed result or a hosted platform result from a local diagnostic.
Keep temporary logs and working copies outside the published tables.

#### Queue worker participation and thread budgets

The queue lifecycle tests need to prove that the requested processes
participate. Counting completed points alone cannot distinguish a
single fast worker from the requested topology. Run the two concurrent
scans with different per-worker thread counts, including a nondefault
count. Record the Julia, FFTW and package settings inside the callback.
Keep the separate unsuccessful task and the attempt, completion,
failure state, queue cleanup and worker teardown assertions.

Before making the first callback on each process finish, record its PID
in a directory private to the scan and wait for all requested processes
to enter. Bound this wait and check participation in the parent because
`runscan` catches exceptions. Keep the two manual workers and the two
repeated four-worker runs. Exercise both branches of the local versus
hosted selection. A single-worker substitution and an ignored thread
setting must be caught. Use shorter waits only in isolated fault probes.
Keep scheduling policy and all production code unchanged.

For the default scan queue, check that the predicted cache path is
live inside the workers. Otherwise a teardown assertion on the wrong
path could pass without ever seeing the file. Share the path calculation,
process count and cleanup checks across the manual and automatic
fixtures. Verify removal of the queue and its pidlock after the
workers return. Keep worker markers separate from output files.

#### Radial example dependencies and axis units

In a fresh process compare loading PyPlot before and after the native
QDHT BLAS initialization. Use an independently invertible matrix with
known entries in Julia and NumPy and require a real canvas draw.
Also run with the QDHT BLAS binding disabled as a diagnostic. For the
three radial demonstrations load their existing PyPlot dependency
before setup. Leave the native BLAS policy and propagation unchanged.
Preserve a separate product finding about dynamic library visibility.

Check both mesh coordinates and labels against the physical arrays.
The plots convert m to cm for distance, m to mm for radius and s to
fs for time. Mark those units on the axes, including the three mirrored
fields. Check the plotted values, the documented units and a full draw
using both the local diagnostic data and the original propagation.

#### CPU library absent in a developer checkout

The recorded native gate always requires a fresh local library.
Separately run the direct Julia tests in an isolated checkout with
the release library omitted. A requested resident solve must still
show the actual Julia stepper, shapes, progress and finite results
when the library cannot be found. Preserve a strict dispatch check
when it is present. Restore the inherited observation and warning
state on exit. Keep the native-only part of the distributed queue
check visible as a skip when necessary. Still execute the worker,
thread, failure, point and cleanup assertions.

Check the isolated path before and after testing. Exercise normal
CPU validation with the library and confirm the preflight rejects
the same absent path when strict validation is requested. A fallback
run never substitutes for a required native or device test.

#### Rectangular modal example

Complete the 18-mode example without changing its propagation or
removing any plot. Preserve both sets of two-dimensional plots for
every mode and the sum. For one-dimensional time and spectral plots,
group the three transverse orders with a common first index.
Labels must distinguish every mode at each distance. Use two
interior positions relative to the actual 15 mm simulation. The
previous absolute values all selected the last saved plane. Use the
same positions for the band-limited and summed comparisons.

Verify the former indexing error separately for time and spectrum.
Exercise the plotting code with distinct amplitudes per mode and
plane. Check labels, modal coverage, summed power and plotted data,
then draw all figures after the full run. Keep the extension's
general limit on the number of simultaneous line styles as a separate
product issue.

#### Step-index comparison planes

The two-metre envelope example requests spectra at 0, 2.5 and 5 m.
The last two select the same output. Compare the entrance, midpoint
and exit using the simulated length. Update the matching optional
time plot and the three inactive examples of the same out-of-range
call. Require unchanged propagation statements. Verify the three
curves against the saved field at their own planes and prove the
old plot repeated its endpoint. Check the remaining examples' distance
arguments before recording the comparison as fixed.

#### Distinguishing native rejection from a return value

A constructor that returns a `NativeIneligible` object has not raised
the exception the caller needs to select a fallback. Require the
expected exception to cross the call boundary. Preserve the check of its
message and rethrow a different exception. Check ordinary success,
a returned exception object, a thrown object with the right and wrong
messages, and an unrelated exception. Keep existing guard cases and
their real constructor calls. Check the shared dispatch observer with
stale, missing and mismatched observations, inherited overrides and an
interrupted solve. It must restore both diagnostic references and
the environment on every exit.

#### Named imports in Julia test items

Check named imports per parsed item, following included helper files
before deciding that a name is unused. Preserve both sources of
`hcubature` for capillary and rectangular mode normalization.
Discard obsolete names from the first interface item, ionisation,
the Rust stepper checks and the two eligibility tests where the
exception type moved into the shared helper. Check that the imports
are the only edited expressions in these items. Validate their
execution with the normal native gate.

#### Distinguishing report status from a short test inventory

When checking rejection of a pytest result, keep valid suite counts
and distinct case names. Change one case outcome or one suite summary
attribute at a time. A skipped case must fail even if the producer
omitted the suite skip count. A nonzero suite count must fail even
when every child looks successful. Check the individual diagnostics
for incomplete, unnamed and repeated cases separately.

For release verification, start with the full passing synthetic report
and leave the recorded count intact when testing raw failures, errors,
skips and collection errors. A short all-pass report with a matching
summary still has to exercise the minimum inventory rule. Use temporary
faults that ignore just one of these outcomes to check that the unit
and release cases fail for the right reason. Preserve the actual parser,
historical minimums and release inputs.

Check that every rejected release fixture identifies its failure
even when the exact wording depends on the Python exception or
platform. Require a nonblank global or per-interpreter message.
Keep the more specific checks for known rejection reasons.

#### Zero dispersion in a guide ending in vacuum

Keep propagation, the plotted quantities and the pressure gradient
of the VUV example unchanged. Use the single-mode and multimode
statistics with the previous wavelength as the seed. Compare with
a bounded search and with the sign of the second derivative on both
sides of a reported zero. Include a constant-pressure control and
a case after a missing value. Separate a failure to find a zero
from a nonphysical wavelength and from a process crash. Compare
the beam width independently on the saved fields, distinguishing
the accepted-step statistics from the interpolation grid.

Retain evidence of a numerical defect as a separate product finding.
A root near a resonance may be one of several. A regression test
for a future fix needs a rule for selecting between them. A successful
headless draw cannot establish that every auxiliary statistic has a
physical value. Use a stable project, precompile cache and native
library during each full demonstration.

#### Coverage after consolidation

Use case transitions, actual assertions and failure controls to decide
whether a requirement survives. Cross-check that review by running
the previous and current cases against the same implementation.
For Julia, compare executable lines in the local Linux coverage
reports. For Python, use the installed package and record executed
lines and conditional branches. Confirm that the original identities
and the new identities really ran. Use a private home, temporary
directories and cache for older fixtures that write to fixed paths.
Separate fixture, scheduler and library changes from changes in
production behavior. Investigate lost lines or branches individually.
A line hit alone cannot show that a result was correct.

Reverse Python case order in a separate process with fresh temporary
state. Check both the collection list and the actual invocation order. Inspect environment, import paths, working directory and NumPy
settings after fixture teardown. Check the reference files before
and after the run.

#### Isolating revision metadata in tooling tests

The wheel manifest refusal and the real non-Apple failure process
must reach the intended guard even when the test sources come from
an archive. Supply a fixed revision only inside these two fixtures.
Keep the normal release commands dependent on actual provenance.
For an unfinished build and an unrecognized format, require the
completed-manifest error before oracle validation or any environment
creation. Verify that the output directory still contains just the
input manifest.

Keep the non-Apple diagnostic a real child process. Run the script
as the main module with its own command line, startup isolation and
only the revision command stubbed. Require the real host rejection,
retained failure report, revision, source digest and lack of runner
artifacts. Recheck the unmodified command in a Git checkout and
verify the fixture behavior in isolated copies without Git metadata.

#### Callable transverse fields

The shared normalization check uses the unscaled vector field to
integrate the second and fourth powers. Keep that independent
reference. The former checks also constructed fields at a specified
longitudinal position and then supplied the transverse coordinates.
Exercise those public calls directly on the same geometries.
Compare the callable raw vector to direct evaluation at an
asymmetric off-axis point. Compare the normalized vector and its
magnitude to the raw vector scaled using the independently integrated
second moment. Include the tapers so that dropping the longitudinal
coordinate changes the answer. Do not recompute the normalization
from a normalized field.

#### Independent build rejection cases

Exercise an unfinished build and an unknown manifest version in
separate output directories. A regression that writes before the
status check must produce an assertion for each invalid manifest.
An artifact left by one failure must never cause a filesystem error
in the next case.

#### Transported test counts

The original source-wheel XML with one passing case also disagreed
with the recorded summary. The first repair kept the count in sync
to prove enforcement of the minimum. A comparison of executed
branches in `inspect_cell` exposed the missing independent check
of agreement. Cover checkout and source wheels separately. An
otherwise valid minimum-sized report must be rejected if its
summary claims one extra pass. A report one below the minimum with
a matching summary must also fail. Keep the complete passing
reports at the threshold and the one-outcome parser checks. Remove
each guard independently in a local control and require the
corresponding assertions to fail.

#### Vincetti interface fixture

For a bare prebuilt mode the high-level interface passes the supplied
mode through unchanged. The gas and pressure arguments also configure
the nonlinear response. Supply the same argon fill to the Vincetti
constructor and to the propagation. Retain the original 15 μm core
radius, six tubes, 700 nm walls, loss setting and pump. A 10 μm tube
radius gives a 5 μm gap. Equal 15 μm radii gave a nominal contact and
a negative gap at floating point precision.

Check the spacing on the constructed mode and distinguish the filled
mode from the same waveguide in vacuum at the pump. The scalar gas
index sets the scale of the index change. The HE11 waveguide correction
increases the change by less than one part per thousand for these
dimensions. Probe for a stable observable of the actual mode used
during propagation. Keep the existing dispatch, vector rejection, shape,
finite-field and field evolution checks. Repeat with the library present
and absent. Use temporary controls for the original gap, an omitted
fill and substitution of the default mode. Do not suppress the
constructor warning or alter production geometry handling.

#### Damped Raman oscillator samples

The normalized single oscillator has a unit time integral. That
integral cannot distinguish equal-area responses at two frequencies
or damping rates. Keep the integral and quadrature error checks.
Evaluate the scalar callable directly at the negative and positive
quarter-period and at the negative extremum in the eleventh cycle.
Causality requires an exact zero before onset. For unit area the
undamped amplitude is Ω + 1/(Ωτ²). The two signed samples must agree
with that amplitude times the exponential envelope, using the known
phase instead of recomputing the sine. A wrong period and a wrong
coherence time should each break the shape check even after
renormalization. Retain the separate molecular and FFT gain cases.

The original and revised line reports both showed executions of
the scalar response body. Julia can omit the method declaration
from the coverage file. Use the actual checks and independent
controls to establish coverage.

#### Checking prebuilt modes during propagation

Use the accepted-step energies to detect replacement of the two
lossless modes with the default lossy HE11 guide. Keep the requested
pulse, grid and windows. Require the Vincetti history within 1e-6 of
the launched energy. Require Zeisberger to retain the pulse within
one percent throughout the solve, allowing for the wider spread
observed in this finite window. These are guards on routing and
energy retention. Use the separate dispersion and matched-field
tests for precision. The no-mode control lost more than half of
the pulse. A lossless vacuum core still conserved energy, so also
require the real refractive index shift. A zero-dispersion root
can be absent for both the correct mode and its replacement.

#### Explicit tube overlap warning

Move the incidental negative-gap execution from the interface
propagation to the existing Vincetti constructor test. A six-tube
ring has a gap equal to core radius minus tube radius. Use the
3 μm core with a 1.5 μm external tube radius for the existing
argon loss check. The valid constructor must emit no warning.
Changing the tube radius to 4 μm gives a 1 μm overlap. Match the
negative-gap warning there and never propagate that geometry.
Keep the eight-tube positive-spacing identity. These two logging
expectations should reject both a silent invalid constructor and
an unconditional warning, independently of the sign of roundoff
at exact contact.

#### Stable worker results across TestItemRunner versions

A package with tests in two roots gave eight passes on both
TestItemRunner 1.1.5 and 1.3.2. The latter changed the output label
from `Package` to the project name, and grouped multiple files in
a directory. This made the ordinary scheduler reject success while
the optional audit report counted directory names as files. The
1.1.5 parser also fails to precompile on Julia 1.14.0-rc2. Release
1.3.2 loads there and satisfies the project's existing bounds.

Use one enclosing Julia testset named `Package` in the bucket runner
for both reporting modes. Keep the scheduler's strict outer-summary
validation. Ensure a failed test or an unmatched selection still exits
unsuccessfully. Leave serial reporting to TestItemRunner.

For the optional TOML report retain the relative paths and names
selected by the filter. Traverse through intermediate directory sets,
including collapsed directories and either path separator, until the
complete file name matches a selected source. Preserve all subsequent
item and child descriptions verbatim, including slashes and repeated
labels. Only omit directory containers with no direct results. Check
that each selected file and item pair occurs exactly once before
creating a report. Count each surviving set's own assertions once.

Cover both tree shapes and rejected inventories in the scheduler
manifest item. Exercise the real bucket on a tiny package with two
roots and multiple items, with and without the optional report. Check
the same expected identities and counts against both installed
runners. Validate the current runner in separate environments using
the project's existing compatibility bounds and the local CPU library.
Retain the earlier resolution to exercise the supported older layout.

Use recorded Julia pass, skip and broken results in the two synthetic
trees. Compare paths, order and direct counts including repeated child
labels. Also reject an unknown directory and a directory holding a
direct result. These checks guard against silently dropping a result
during normalization. Independently probe selection failures, failed
assertions and explicit skips in the actual worker process.

#### Discover Julia tests only inside the maintained roots

Two independent failures occurred before a test could run. The older
runner parsed a separate checkout of another package's tests inside
the ignored evidence directory. In a second run a concurrent example
test created and removed a temporary Julia file between enumeration
and reading. Both failures preceded the name and tag filter. Applying
that filter later cannot protect discovery from either failure.

Use `TestItemRunner.run_tests` on each directory in `test/test_roots.txt`
for serial and bucket execution. This is already the discovery API in
the independent manifest check. Run under one outer Julia testset for
a single exit status and summary. Preserve per-item source locations,
working directories and environment, exact selections and the serial
empty-group error. The runner supplies `Test`. Each test or shared helper
must import its own package bindings because the two test directories
have no package manifest of their own. Check all 139 existing items
under serial, bucket and library-absent configurations. No shared test
setup spans the two roots.

Keep the inventory design above. Use the known root order to prepend
the repository-relative path to each file, even for a bucket that
selects items from only one of the two roots. Verify both root sets
are accounted for and check any intermediate directory before
omitting it from the inventory. A malformed declaration outside both
directories must be harmless. The same malformed input inside a root
must still fail discovery. A same-named item elsewhere must never
satisfy a requested item. Check both runners and both reporting modes
with a package containing these controls. Leave dependencies unchanged.

For the root-count control, supply one additional root name with no
selected items. A truncated zip then sees every expected item and would
otherwise succeed. A shorter root list would also leave pending items
and could mask a missing root-count check. Exercise the inventory checks
with isolated faulty copies of the reporting helper.

#### Separate worker exit status and assertion summaries

A worker selected a real test, printed a passing summary and then
reported an unmatched selection with exit code 1. Existing timing
fixtures combined an empty summary and a failed process. A check
that ignored the exit code could still pass those fixtures.

Exercise the scheduler's UTF-8 failure output through a single-worker
run. Cover a passing summary with a nonzero exit and a failed summary
with exit zero. Require a failed group in both cases, the correct
counts and the complete diagnostic between the log delimiters. Keep
the direct code-page test. For the timing refresh give the failing
process a valid summary and the successful process an empty one.
Require the expected diagnostic and the unchanged prior manifest.
Capture successful mock output in the preflight test and check the
assigned items, worker count and CI setting. Check that the updated
tests reject either missing signal independently.

Give each timing subtest its own temporary directory and initial
manifest. Removing the process-status check allowed the first subtest
to overwrite the shared file and falsely implicated the second
subtest. Require each isolated fault to fail only its corresponding
status or summary check.

The failure-only timing tests accepted an updater that rejected
every measurement. Add a successful end-to-end timing refresh with
two item keys from the same file in reverse alphabetical order.
Use one worker, a private clock advanced by exactly representable
durations, temporary logs and a temporary manifest. Check the raw
durations, retained UTF-8 header, removal of stale entries, sorted
one-decimal serialization and reloaded timings. Real timing files
and historical measurements stay untouched.

#### Release job fixture and reproducible omissions

The CI refusal test built the successful job list by calling the same
`required_jobs()` it then passed to the verifier. Losing a job from
the policy could also erase every example for it. Iterating the returned
set changed the order of 140 subtests across fresh processes. The 35
job omissions had no individual subtest boundaries, so one missed
rejection would prevent review of the remaining jobs.

Use a sorted, literal snapshot of the required successful job names
in `test/test_release.py`. Expand the checked-in
[workflow](../../../.github/workflows/run_tests.yml) independently in
the audit environment. Check the five single jobs, fourteen Julia
matrix entries and sixteen standalone wheel entries. The benchmark
publication on pushes to main is optional for release acceptance.
Keep parsing and YAML dependencies out of the portable test module.
Check the full snapshot against the policy before testing refusals.

Keep each of the existing four outcomes per job. Label each missing
job separately and require its name in the rejection. Check one
duplicate success in a complete report, with the optional publication
present as a control. Exercise removed and renamed policy entries,
accepted missing jobs, accepted duplicates and an incorrect diagnostic
in isolated copies. Verify the same identities in multiple fresh
interpreters with different hash seeds.

#### Independent propagation setups for equal-density mixtures

The workflow-like I/O logs report two definitions of `aeff(Any)` in
[`test_mixtures.jl`](../../../test/test_mixtures.jl). The two solves
finish in order, so equality at the end does not prove isolation.
The named methods share a scope and both close over a reassigned mode.

Build each solve in one local function. Construct a fresh input,
mode, linear operator, area closure, transform, statistics collector and
memory output per invocation. Pass species, pressures, number density
callbacks and Kerr responses explicitly. Keep one real grid, all
refractivity inputs and the pressure obtained by inverting the density
at half the original number density. Verify a scalar history for one
gas and two equal species rows for the split gas at all accepted
steps. Compare every in-band save independently against the original
relative bound of 1e-8. This implies the combined norm bound and
prevents dilution of a bad interior save. Keep nonzero launch and
evolution checks. Set the single-gas Kerr coefficient to zero at the
same pressure to verify that the reference actually detects a missing
nonlinear response.

Use isolated controls to delete the response, corrupt one interior
save and misreport density. Verify the original warning on the prior
snapshot and a quiet method table under workflow flags with both
runner versions. Check the final fixture with and without the native
library, compare original and revised coverage, then repeat serial
and parallel validation. Keep the earlier snapshots and record
changes in direct assertion counts.

#### Classify warnings from the final Julia runs

Compare diagnostics from the serial, grouped and local workflow
runs with the inputs and the configuration of the worker that
produced them. Distinguish the intentional scan failures, forced
overwrites, compatibility calls and optional device probes from
warnings on ordinary public inputs. Do not filter the test runners.

For the tabulated mirror, compare the documented public argument
order with a transfer function built from the same arrays. Check
the input copy, a nontrivial effect, the expected GDD phase curvature
and the actual caller of any warning. Exercise both supported runner
environments. Track an internal call to a deprecated method separately
from a test that deliberately exercises an older public name.

#### Check execution when a Julia test file has no LCOV entries

Join the worker selections, exit codes, summaries and item reports by
group, relative source path and test name. For an item that is absent
from LCOV, verify its own results or the alternate configuration that
ran a conditional branch. Distinguish the file containing a test item
from the implementation and shared helpers it executes.

Use the scan argument ownership case to check this on both runner
versions. Run the actual worker with and without optional reports and
nonempty process arguments. Check restoration at exit. In separate
disposable copies, return the process argument vector itself from
`_scan_default_args` in place of the defensive copy. Verify that the
ownership check fails, the process exits unsuccessfully and no success
report survives. Keep the test, production files and release artifacts
in the checkout unchanged.

#### Isolate repeated workflow runs from diagnostic precompilation

A Julia 1.12.6 physics worker received SIGSEGV while another local
diagnostic was precompiling the package in the same writable depot.
Keep the failed logs and the host core. Compare the stack and time
of the signal with the cache and library records. Record what was
observed without inferring a numerical discrepancy from a process
failure.

Repeat the entire Linux workflow selection in a fresh copy of all
398 inputs. Use a private first depot, unchanged dependency caches
and no outside precompilation in the first depot for the life of the
run. Preserve per-group preflight logs and check the loaded package,
release library and compiled package images before and after each
group. Run the failing assignment independently with the original
flags and a second private depot. Compare the successful executions
to the previous selection and the separate CPU gate. An interrupted
group contributes no successful count. Keep the runner's failure
status and the original tolerances.

#### Distinguish a handled index error from the signal

Use a private process to observe calls of `Base.to_index` on
`nothing` in the one- and two-mode fixture from `test_modes.jl`.
Delegate to the original method and inspect the successful field
and width statistics. This observation cannot supply frames missing
from the core.

Check compiled package reuse in a third isolated checkout, with
processes started one at a time. Compare two identical loads with
the diagnostic's argument hook, load path and depot search order.
Record the selected package, cache identity and invalidation reason.
Do not overwrite any object mapped by a running test. Use the result
to improve the instructions for concurrent local validation.

#### Recheck ownership with independent package caches

Use four new copies and separate first depots for the two scan
fixtures on each runtime. Start one process at a time for each
copy. Check the source tree, initial depot, loaded package and
argument restoration on both outcomes. Compare all eight results
with the earlier controls. Keep the earlier signal and incomplete
physics group in the log even if the ownership results agree.

#### Compare incremental worker coverage on the second runtime

Use the complete Julia 1.13.6 worker assignments before and after
changing the runner, restricting discovery to the maintained test
roots and separating the mixture fixtures. Hold the implementation
and native library fixed. Compare positive LCOV records within that
runtime both by group and across the eight-group union. Inspect any
lost records and separate movement between groups from missing
coverage. Use the 1.12.6 original-suite comparison for the audit
baseline. Do not infer a regression from raw hit counts between
different Julia versions.

#### Compare numerical observations across execution modes

The Julia CPU gate assigns four Julia, BLAS and OpenMP threads per
native worker. The independent serial run uses one. Both passed
the same checks, but some printed numerical values differ. Compare
the same `rust` group in isolated Julia processes at those settings.
Hold the source hashes, release library, dependency search, group
selection and FFTW planning mode fixed. Record the FFTW thread
count selected by the package.

Preserve every per-case acceptance threshold. Compare the multiset
of labelled records, including each pair of field errors and each
effect and separation pair. Preserve multiplicity. Within a metric,
compare sorted values as an additional diagnostic. Sorted values are
not case identities. Do not assign an individual change to FFTW,
BLAS or a particular test from this comparison alone.

#### Keep failure status across sibling workers

The interrupted physics group printed the count from the successful
worker even though the scheduler returned failure. Verify that
`run_groups` retains a failure when another bucket in the same group
passes. Verify the status of an independent successful group in
the same pool. Keep log emission, explicit assertion failure and
failed process with a passing summary as separate requirements.

First replace the accumulated status in memory with the last bucket's
status. Check the existing scheduler tests. Also test a status shared
across groups. If current cases allow these errors, extend the failed
worker fixture to include a successful sibling, a separate group and
the no-summary outcome seen on a process signal. Use temporary logs
and deterministic assignments. Do not require actual signals or depend
on thread completion order. Compare before and after against the
faults and the original runner. Recheck tooling, the XML and subtest
inventory and the command that runs these cases alongside the wrapper.
Keep the existing process and summary policy.

#### Verify the actual default group batches

The worker-budget test summed three configured limits per group.
With two empty test roots it passed without scheduling any work.
Exercise `run_full_gate.main` with its real group reader, discovery,
timings and bin packing. Intercept only the worker launch. Check that
each maintained group runs once, every scheduled bucket has work,
and every discovered item is assigned with its multiplicity.
Keep the configured per-group limits and enforce the reference
budget on the actual simultaneous workers. Preserve evidence that
the default configuration uses batching. Check failure sensitivity
by ignoring limits, dropping or duplicating a bucket or group and
using empty roots. Keep the scheduler policy and timings unchanged.

#### Repeat the single-thread control

The four-thread native run reproduced the CPU gate's printed values.
Two single-thread executions with different group selections passed
but differed in small numerical diagnostics. Repeat the isolated
native command with the same project, first depot, thread settings
and loaded package files. Check exact repeatability separately from
the per-case numerical limits. Keep the evidence for all earlier
settings and do not tune a tolerance from a printed diagnostic.

#### Check repeated bodies and parameter values

Compare the registered tests a second way. Ignore their names and
source locations and compare their parsed bodies. For pytest,
collect the actual parameter sets in each installed environment.
Compare values and types within each method, preserving array shapes,
dictionary order, signed zeros and callable implementations. Review
any matches against the inputs, fixtures, backend and requirements.
For unittest subtests, check occurrences within the same method.
Identical code can exercise different behavior through its arguments
or setup. Keep independent controls when the failure they detect
would be lost. Cross-check the selections against the register.
Use these checks to supplement the individual decisions.

## 67. Numerical corrections after the test audit

### Spatial operators at the requested position

Use one CPU dispatcher for all position-dependent updates. The active
geometry owns the last position, operator version and any normalization
or density used in its RHS. At each stage, reframe, acceptance, retry,
interpolation and operator inspection, refresh that geometry at the
later argument of the propagator. Constant operators do no work.
Retain the [endpoint exponential](MATH.md#2-interaction-picture-dormand-prince-54)
and its cache. Reading an interpolant may move the cache but must leave
the accepted field, seven stages and pending FSAL transfer intact.
The density and β₁ diagnostic requires mode-averaged gradient data and
must return its documented error for other handles.

Exercise both dense orders, repeated and nonmonotone interior queries,
neighbors of both endpoints, the next step and direct operator reads.
Keep the analytic zero-response taper, nonlinear tapers and graded
free-space control. Compare both accepted states and the requested
distance against Julia. Use the [original one-step probe](../TEST_AUDIT_LOG.md#2026-12-27--variable-spatial-dense-output)
to distinguish the stale operator from the β₁ error.

### Reduced capillary attenuation

Write `g = c/(ωa)` and `u = unm`. In the reduced model the quantity
**subtracted** from the core index is `u²g²(1/2 - i vn g)` with loss
and `u²g²/2` without it. The scalar Julia and standalone Python index
already add the positive imaginary term. Correct the Julia waveguide
term supplied to both batch paths and to the pressure gradient. The
resident taper builds its own term. Use the reduced expression and
its product derivative there too, retaining the full-model square.
The taper ABI carries a single model and loss switch. Use Julia for a
collection that would require different switches across modes.

Compare signed loss across the active band and linear attenuation
against the constant operator. Cover both batch implementations, fixed
and variable radii, gradients, full and lossless controls. A comparison
between two consumers of the same waveguide term cannot establish its
sign.

### Higher radial modes

Replace the short J₀ and J₁ expansions with the portable Rust
`libm` functions, using one implementation across the former boundary
at 8. Use CUDA's double-precision J₀ and J₁ in the device evaluator.
Keep Miller recurrence for larger orders, Julia's supplied QDHT matrix
and the existing root search. Verify absolute error at roots, even
and odd parity, signed zeros, the transition, and higher oscillations.
Compare the normalized projected columns against the independent
[overlap calculation](../TEST_AUDIT_LOG.md#2026-12-30--modal-launch-projection)
as well as checking the full field. Exercise CPU and CUDA independently.

### Spectral boundaries

For the real Raman intensity without third harmonics, retain DC and
even Nyquist, double the strictly positive bins through `(n-1)÷2`,
then clear all negative frequencies. Test the half squared modulus
on the original even and odd signals, including the highest positive
odd bin, and repeat with reused scratch. Check each calling geometry
and compare CUDA and Python with the same analytic controls.

Use integer offsets around `n÷2` for the centered angular-frequency
axis, including exactly one DC bin. In the Wigner transform, match
the padded transform length to the field, use inverse shifts to recover
FFT order, center the delay and crop the actual unpadded samples. Check
odd and even sampling, peak location and the time marginal. Preserve
the unshifted FFTW convention in simulation grids.

### Zero-dispersion tracking

Seed each mode independently from a bounded search. Continue the
previous branch by a local solve from the last valid wavelength.
Accept only finite positive roots inside the requested closed interval
with a local sign change. If continuation fails, look for a crossing
near the last root before retrying the interval search. Keep the last
valid seed on a miss, returning NaN only for that sample. A tracker
with no initial root must also be able to acquire one later. In a
multi-root spectrum favor continuity over changing to a different
crossing solely because a broad bracket finds it first. Compare the
single-mode and collection statistics, a known two-root spectrum,
the near-vacuum helium profile, a constant fill and a genuine miss.
The statistic must not alter propagation or accepted-step boundaries.

The sign probes themselves may reach outside a mode's fitted band.
Retry a domain-limited or nonfinite probe one decade closer to the
candidate, still outside the seeded solver's tolerance. If the sign
cannot be verified, treat it as a miss and preserve the last seed.
Propagate unrelated errors from custom mode code. Check a known
crossing close to a moving fit boundary, its loss and recovery.

#### Curvature in a graded capillary

Near vacuum the vacuum part of β dominates the second difference.
A wide adaptive stencil can span several extrema of the tabulated
cladding dispersion. A sign change of that approximation alone is
insufficient. For a fixed bore with a graded gas core evaluate β₂
from the residual β − ω/c. Write χ = γρ and W for the waveguide
term. In the full model evaluate the excess index as
`real((χ − W)/(sqrt(1 + χ − W) + 1))`, preserving the index floor.
The reduced model uses `real(χ/2 − W)`. Use a five-point second
difference with step 10⁻⁴ω, resolving nearby spline features without
subtracting the vacuum term numerically. Leave β, β₁, higher orders
and other mode implementations unchanged. Check convergence on
halving the spacing using the original full β at high precision.

On a large displacement or failed continuation, check for nearer
crossings on both sides of the last valid wavelength. Search successive
intervals of 0.1% of that wavelength up to a 10% displacement or the
distance to the seeded candidate, whichever is smaller. Prefer the
closest verified crossing in the first occupied interval, then the
seeded candidate and finally the full bracket. This defines a local
branch at the search resolution. It does not enumerate every zero.
A scalar and a collection must select the same branch. Compare the
last accepted samples of the VUV simulation and a uniform sweep with
a separate fixed-pressure control. Recheck the field with a matched
launch, integration settings and binary while changing only statistics.
Match the initial Julia FFTW cache as well. With adaptive integration
the last step inside the guide can land at different pressures.
At two such positions check that the collection tracker can lose the
fourth crossing and then the third while retaining both lower modes.
Probe the curvature independently on the remaining branches and check
that all modes recover when returning to the entrance.

### Preserve the spline interval after missing dispersion

The original tracker could reuse NaN as the next initial wavelength.
The resulting nonfinite query could alter the cladding used in
propagation after statistics returned. Keep invalid seeds out of the
root search. Independently make the [interval cache](#21-spline-finder-initialization-repair-discovered-by-the-python-mode-oracle)
safe after a failed material probe. A NaN query on a nonuniform
spline should produce NaN without changing the next valid query.
Select the last interval for the missing argument, consistent with
its previous warm lookup and the sorted position of NaN, without
updating either cached coordinate. For a different argument type
use an uncached binary search. Rounding an extended-precision
point just below a knot to the knot itself would otherwise associate
the next Float64 query with the wrong interval.

Verify the search against clamped binary search for fresh and warm
queries. Check the cladding against a fresh silica fit, and compare
the four-mode linear operator before and after replaying the old
failed wavelength search. Compare full trajectories with statistics
enabled and disabled on identical inputs. Preserve the comparison
with the historical field even where the original propagation used
the wrong interval.

## 68. Data integrity and startup after the audit

### HDF5 writes and restarts

Resolve paths relative to the selected group, including `meta`.
An existing group can receive additional children. A leaf can never
replace a group, even with force. Preflight each dictionary before
writing so a duplicate cannot leave a partially applied request.
`HDF5Output` warns and leaves the call unapplied on a duplicate.
This keeps a resumed solve's original metadata and allows the verified
cache and solution append paths to continue. `Utils.save_dict_h5`
preserves its duplicate error. Explicit force replaces only the named
leaves, permitting changes of type and shape. Write a temporary dataset
before unlinking the original. Keep explicit whole-file replacement
with `rmold=true` distinct. Verify byte-for-byte refusal, sibling
preservation, nested groups, metadata and a successful restart.

### Queue completion

The Rust handle has no proof of completion once a file disappears.
Reject missing files, including a retired queue, with the I/O status
`-2`. Return `-1` for null handles or out-of-range indices before I/O.
Keep an existing queue readable and unchanged on rejection. Julia's
`QueueExec` uses its own pidlock protocol. After observing completion
under the lock it may remove the queue. A missing file on a subsequent
claim is normal retirement. A worker that still owns a claim must
report loss of the file when trying to record its result.

### Device rates and solver callbacks

In the shared CUDA PPT kernel, handle nonfinite fields exactly like
above-limit fields. Clamp to the last knot by default and report a
strict error before consuming rates. Check both direct launches and
public calls, and read the strict error in all resident call sites.
Keep nonfinite trials subject to the controller's rejection rules.
The default `AMALTHEA_USE_RUST_STEPPER` setting is unchanged. Select
the callback stepper only when both runtime callback pointers have
been installed. Guard explicit stepping too. Check cold precompilation,
warm imports and first solve with the flag enabled before removing
the temporary loader workaround.

### Local process stability

Keep separate copies of project sources, writable Julia depots and
release libraries for concurrent runs. Retain the checksums and inodes
of mapped code throughout the full VUV replay. Verify the accepted
statistics separately from the saved grid and from the accepted point
beyond the requested distance. A successful repeat establishes the
observed behavior with stable images. It cannot identify the cause of
a historical signal.

## 69. Numerical admission of CPU workloads

Use identical grids, controls, fixed steps, accepted states, requested
positions and thresholds in all three sizes. Preserve the original
reports. Changing a Julia calculation needs an independent reference
for the revised value as well as agreement with Rust.

### Frame velocity in a pressure gradient

Isolate pure linear propagation with Kerr disabled and use a 1024-bit
derivative of the full scalar propagation constant as an independent
reference. Test the first endpoint and both constant-radius pressure
profiles. In the graded Marcatili specialisation use the
[chain rule for β₁](BETA1_ANALYTIC.md) with the already available
material and waveguide derivatives. This avoids subtracting nearly equal
values of the full propagation constant in Float64. Leave general modes
and arbitrary profile closures on the existing dispersion calculation.
Retain the density, cold setup, zero-loss and nonlinear controls.

### Independent Python pressure frame

The scalar profile exporter must record both the public mode derivative
and the frame used to construct the operator. A graded RealGrid
capillary with a fixed bore uses `Capillary._gradient_beta1`. Injecting
`Modes.dispersion` as the frame in this case changes one operand in
the same-input cancellation check. Keep the original mode comparison
and separately compare the frame. Use the actual frame with Julia's
neff when checking assembly. Retain the 1e-13 setup and interval
limits and the 1e-6 independent trajectory limit. Export the standard
frame as well for scalar cases that use the generic derivative.
The mixture fixture format stays unchanged.

In the standalone Python scalar solver use the [chain rule](BETA1_ANALYTIC.md)
only for the same fixed-radius, single-gas, two-point or multipoint
carrier-resolved profiles. Compute the coefficients once at the
carrier. Evaluate the gas susceptibility and its logarithmic frequency
derivative by a complex step in the existing real analytic gas fits.
For the silica index use the derivative of each real cubic spline,
then differentiate the wall parameter and full or reduced waveguide
term. With a dot denoting ω times the derivative, the full model
uses `n = sqrt(1 + γρ − W)` and `ṅ = (γ̇ρ − Ẇ)/(2n)`. The reduced
model uses `n = 1 + γρ/2 − W` and `ṅ = γ̇ρ/2 − Ẇ`. Evaluate
`real(n + ṅ)/c` at the requested density, including the ends and
extrapolated positions. Preserve loss handling for HE, TE and TM.
Keep scalar callbacks, mixtures, modal propagation, envelopes and
the public dispersion API on their existing paths. Check the
derivatives independently on all supported gas fits, both models,
the three families, both loss flags and a vacuum endpoint.

### Precision of the cladding derivative

The silica spline was fitted at Float64 precision. Reusing its
Float64 recurrence buffers during a BigFloat query rounds away
the displacement used for high-precision differences. Both the
separated waveguide derivative and a direct β difference then
lose the wall slope. Use BigFloat scratch for BigFloat queries,
keeping the fitted knots, coefficients, interval lookup and normal
Float64 buffer reuse. This preserves sensitivity to small shifts
of the argument within the fitted spline. It cannot improve the
precision of the original glass table.

Check sub-ULP displacements on the real and imaginary splines
against the differentiated Dierckx fit. Compare the full β reference
against the separately differentiated gas and cladding in Python.
Repeat the graded and taper tests and workload admission with
the corrected derivative. Leave the Float64 VUV trajectory alone
and repeat its independent high-precision verification.

### Envelope vibration

Compare the delayed oscillator recurrence with a sampled, tapered
impulse at identical temporal oversampling, increasing resolution
separately from the longitudinal step. A single damped oscillator on
the CPU mode-averaged envelope path can use the existing sampled FFT
interface. Generate the time samples once at the verified constant
density, including the pressure-dependent decay. Compare to Julia's
independent FFT convolution at coarse and refined spacings with a
Kerr-only control. Preserve the existing multi-oscillator, carrier,
spatial and legacy routes and their own acceptance tests. Do not
infer an upstream timing result from these local comparisons.

#### Sampled vibration on CUDA

The first strict GPU run showed a 5.40e-4 stage discrepancy when
the CPU switched to samples and CUDA still ran the recurrence. Reuse
the existing mode-averaged convolution plans for the same Julia
samples on both backends. Keep the existing eligibility policy,
oscillator limit and exported signature. Require one finite sample
per oversampled time point, positive finite spacing, nonnegative
finite density and a configured envelope handle without an installed
Raman response. Copy and zero-pad once during setup. Form the spectrum
on the device and scale by dt/(2N) for cuFFT's unnormalised inverse.
Share the allocation, upload, plan creation and commit sequence with
the intermediate-broadening model. Preserve the previous state on
any failure and release every staged resource. Test failed setup,
invalid samples, repeated installation and reuse of the original
state. Compare stages, accepted steps and interpolated fields with
the CPU and Julia FFT routes. Keep the original CPU/GPU tolerances,
tighten the Julia comparison and retain the Kerr-only control.

## 70. API, plotting and compatibility after the audit

### Radial BLAS binding and projection

Use a handle-local symbol lookup for Julia's configured
libblastrampoline. Never promote its symbols into the process-wide
search path. Verify Julia's ILP64 configuration and native QDHT
dispatch, the separate NumPy LP64 consumer, both load orders and
actual canvas rendering. Leave the automatic and forced acceleration
policies available. At the separate Python point binding, check both
components of every unweighted projection before returning to NumPy.
Keep the checked weighted reduction and the public quadrature checks.
Repeated rows must neither conceal overflow nor poison later calls.

### Inputs and metadata

Use the existing recursive field scaling for all time pulse shapes.
Split energy or peak power by the squared axis factors, add signed
quarter-cycle phase to the second axis and preserve the propagator
on each output. Exercise public setup, including field data and
unchanged linear inputs. Use the declared TOML standard library for
material files. Delegate named tuples to keyword registration and
verify gas and glass units. Reconstruct explicitly filled modes from
the supplied output's mode metadata, respecting caller pressure even
if the output carries a different fill. For direct PPT construction,
convert real correction inputs to the constructor's Float64 storage.
A missing correction means zero. Keep material-specific defaults and
the ion's conversion to atomic units.

### Statistics and modal plots

Separate species from mode axes. Preserve individual gas densities,
label components by their input order where names are unavailable,
and show a fraction only when the numerator can be paired with the
corresponding denominator. A total electron density uses total gas
density. Retain the equal-gas example's separate total view. Do not
alter the result dictionary. Summarize mixture response types without
formatting their arrays. Keep geometry, eligibility condition and
fallback guidance. Give each plotted mode a consistent colour and
vary line style by distance, with explicit labels for both. Check the
five-mode boundary, six and eighteen modes, subsets and sums.

### Julia compatibility

Forward tabulated mirrors using count-first argument order. Verify
the same transfer function and signed recovery under deprecation
checks. Move type bounds inside the element type of heterogeneous
varargs. Require mixed fields, named inputs and different concrete
subtypes of supported modes to retain dispatch, including cold
package loading on Julia 1.11 and 1.12.

#### Continuous-wave power fluctuations

The field test measures diversity across five independently seeded
realisations at each time sample. Average their sample standard
deviations over the flat part of the time window. Compute this
directly on each row of the same matrix used for average power.
The equivalent dimensional reduction in Statistics 1.11.1 calls
a two-argument Base helper absent from Julia 1.14.0-rc2.
Keep the seeds, sample correction, window, average-power tolerance
and 10 W lower bound. Compare the two calculations where both work
and require that repeating a single realisation fails the diversity
criterion. Verify the original test with the bundled Statistics and
the revised test with the earlier manifest. No application or
dependency change is needed.

## 71. Envelope plasma and the performance boundary

### Complex envelope fields

Defer a new plasma model. `PlasmaScalar!` stores real-valued state
and takes a resolved electric field as input. Taking the modulus or
dropping the imaginary part of an analytic signal would define a new
ionisation model. No such choice has an independent validated reference
here. Explicit `true`, `:PPT` and `:ADK` must explain the same
full-field requirement at the public API. Keep default envelope runs
and `plasma=false` free of plasma. Leave low-level comparison inputs
intact, including the failing cases at each size. Preserve the
[support limit](NATIVE_SUPPORT_MATRIX.md#mode-averaged-transmodeavg).

Reconsider only after specifying the carrier and intensity convention,
ionisation, losses and current for complex fields, and validating that
model against carrier-resolved controls in Julia. Require native
agreement, nonzero feature effects and admission at all three sizes
before any timing.

### Local modal profile

Recover a new uninstrumented control from the preserved §65 checkout
including the audit edits. Keep its sources, wheel and installed files
distinct from the corrected candidate. Generate the Julia comparison
planes and same-input responses anew. Use matched, single-threaded,
pinned workers and the [paired protocol](TESTING.md#local-modal-comparisons).
Do not reuse a timing as the baseline for a different wheel.

For diagnosis only, in a private copy of the corrected build, count
radial batches and points and time synthesis, evaluation, projection
and reduction. Within each envelope point separate padding, inverse
transform, scaling, Kerr, temporal window, forward transform, cropping
and final scaling. Reset counters after setup and read them after
solving. Record timing overhead against the matching uninstrumented
build. Keep diagnostic hooks out of the shipped libraries. Select an
optimization only after inspecting the breakdown. Preserve the adaptive
integration and the numerical and stability conditions of §65.

### Envelope work per temporal sample

The [measured breakdown](PORT_LOG.md#2027-01-02--local-modal-temporal-breakdown--codex)
puts vector Kerr ahead of both transforms combined. Scalar Kerr
and normalization each cost about one millisecond. The measured
grids also pack and crop two equal lengths. Evaluate the following
in isolated, uninstrumented builds, with the same solver settings.

1. Use a real ¾ Kerr coefficient. The envelope polarization starts
   with the instantaneous response. Assign it directly for every
   sample, retaining both vector cross terms, their conjugates and
   the scalar intensity. Avoid clearing an array before assigning
   every element. For the Kerr-only modal envelope apply the real
   temporal window to the completed response in the same loop.
   In the mode average, keep windowing **after** any Raman additions.
   Preserve the two multiplications in scalar spectral normalization
   in order when checking a single pass over the arrays.
2. Measure the gain from removing redundant packing and cropping
   separately. At equal, even envelope lengths the two halves
   occupy the whole spectrum, the scale is exactly one, and there
   is no padding. Permit a direct output into the final buffer.
   Keep the existing half-bin convention for different or odd
   lengths. Preserve caller-owned spectral inputs, including FFTW
   plans whose interface requires a mutable input. Compare the
   portable immutable-input RustFFT interface if it avoids another
   pass. Reserve the actual plan's required workspace in advance.
3. Retain only clear, repeatable solve and complete-time gains
   compared with both the corrected build and the restored §65
   implementation. Check per-point and end-to-end results, including
   signed reductions and field digests. Do not use an instrumented
   timing to claim a speedup. Keep the integration order, point
   ordering, adaptive retry and evaluation accounting unchanged.
   Check zero and nonzero responses in reused buffers, both
   polarizations, oversampling, nonuniform windows, FFT plan
   selection, noise and sampled Raman. Validate any shared change
   with the local Julia and hardware gates as well as installed wheels.

Use the isotropic form of envelope Kerr as the independent test
oracle. For polarization component u and field E it is
`κ (2 |E|² u + (E ⋅ E) conj(u)) / 4`, with no conjugation in
the second dot product. Synthesize time samples from signed
frequency indices and compare the projection of their windowed
response by a direct DFT. Include the negative Nyquist frequency,
both components with different phases, a nonuniform complex
prefactor, equal and longer time grids and a zero input between
two nonzero points. Keep the shared-scratch concurrency tests,
which check a different property.
