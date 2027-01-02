# Test audit log

[Final results](#2026-12-30--final-test-audit-reconciliation) · [Audit checklist](BACKLOG.md#test-suite-audit) ·
[Validation rules](native-port/TESTING.md) ·
[Execution history](native-port/PORT_LOG.md)

Use this file to track the review and improvement of every test in the
repository. Append dated findings and verification results. Keep earlier
decisions visible when a case is renamed, merged, removed or reopened.

## Starting inventory — 2026-12-25

Local `main` at `4cb62814` with the uncommitted work through
[§65](native-port/PLANS.md#65-accumulate-the-radial-gk21-rule-in-rust-2026-12-25).
This is the original count of source declarations before individual
reviews. See the [review register](#review-register) for runner identities
and the decisions made during the audit.

| Area | Initial source count | Discovery and setup to check |
|---|---:|---|
| Julia | 135 `@testitem` declarations in 116 files under `test/`, plus 4 in 4 files under `amalthea/tests/` | Compare [serial filtering](../../test/runtests.jl#L28), [parallel discovery](../../test/parallel_group_tests.py#L109), [roots](../../test/test_roots.txt), [groups](../../test/test_groups.txt) and the [manifest test](../../test/test_test_manifest.jl). Include nested cases and example runs. |
| Rust | 114 literal `#[test]` attributes in 18 files | Check unit, integration and doc tests, features and platform guards. The [build-policy target](../../amalthea/tests/build_policy.rs) includes tests from `build.rs`. Check [HDF5 selection](../../test/run_rust_hdf5.jl) and CUDA requirements. |
| Julia-backed Python | 30 `test_*` functions or methods in 6 files | Check [wrapper tests](../../python/tests/), Julia initialization, actual native library, environment isolation and backend skips. |
| Standalone Python | 222 `test_*` functions or methods in 27 files | Check [wheel tests](../../python-native/tests/), both installed wheel origins, independent Julia fixtures, dispatch and parameter combinations. |
| Test and release tooling | 122 `test_*` functions or methods in 11 files | Check `test/test_*.py`, including scripts invoked individually, validation and benchmark guards, packaging and release checks. |

Counted line-leading Julia and Rust declarations and Python syntax-tree
function definitions in `test_*.py` on the working tree. The counts exclude
parameter expansion and can miss generated or nonstandard cases. In
particular, [`test_roots()`](../../test/parallel_group_tests.py#L71) is a
scheduler helper. Review it as infrastructure.

**Discovery follow-up.** Compare runner listings and actual execution reports
with the source inventory. Cover both Cargo manifests, all eight Julia groups,
pytest and unittest entry points, [workflow selections](../../.github/workflows/),
examples, documentation checks, benchmark correctness checks and release
smokes. Include tests outside conventional directories. Record every missing,
unexpected, filtered or duplicated case and the configuration that explains
it. Preserve the initial inventory so removals remain traceable.

### Julia scheduler check

On 2026-12-25, the local parallel scheduler returned 139 unique item IDs.
Each of the 139 parsed declarations had exactly one maintained group tag.
The groups contained 14 physics, 86 rust, 8 sim_interface, 6 sim_multimode,
7 sim_propagation, 8 io, 9 fields and 1 examples item. Compare the actual
serial TestItemRunner file and name pairs with the parallel selections,
including multi-item files. This check did not execute Julia or test bodies.
See the [local evidence](native-port/PORT_LOG.md#2026-12-25--test-audit-inventory--codex).

## Review criteria

| Check | Evidence to record |
|---|---|
| Correctness | State the requirement and a failure the test should detect. Verify the expected result, independent reference, units, dimensions, boundaries and tolerances. Use a negative control or known failing example where practical. Confirm the feature changes the result more than the asserted tolerance. |
| Setup and execution | Check discovery, tags, fixtures, input realism, reference provenance, dependency versions, actual backend, seeds, temporary paths, cleanup, parallel isolation and environment restoration. Confirm skips are justified and a fallback cannot silently pass a backend test. |
| Good practices | Check clarity, focused assertions, useful failure messages, deterministic behavior, independence from test order, appropriate mocking, portability and runtime cost. Identify missing edge cases, fragile implementation assumptions and needless duplication. |
| Value and action | Identify unique regression coverage. Keep, improve, merge, replace or remove the case. Record the reason and implement the change. If the test exposes a product defect, preserve the reproducer and link the defect. |
| Verification | Record before/after results, actual cases exercised, commands, environment, revision or local diff, evidence location and remaining gaps. Check the affected suite and discovery again. Report skips, expected failures and blocked checks separately. |

For **merge, replace or remove**, name the surviving test and map each
assertion, boundary, backend and historical regression it covers, or cite
why the behavior is obsolete. Verify the survivor catches the relevant
failure. Different inputs, execution paths and independent oracles can
justify similar tests. Slowness, flakiness or a current failure alone
does not establish redundancy. Update runner manifests, expected counts,
timing files and references when a change affects them.

## Review register

The [source inventory](#starting-inventory--2026-12-25) counts
declarations. [Runner discovery](#discovery-baseline) expands them into
**1,382 original cases**. The reviewed suite contains **1,459**.
The final scan matched all 139 Julia items, 112 Rust tests and 407
Python definitions in 183 files. The Python definitions expand to
1,208 runnable cases.

To find a decision, look up the source path and case name in the
tab-separated tables below. Each `review` field lists one or more
heading anchors in this log, separated by commas. Append `#` and
an anchor to this file's URL. The linked section gives the reason
for the decision, the failure it should detect and the local evidence.
For a name from the old suite, first look it up in the
[transition table](test-audit/transitions.tsv).

| Runner | Original | Reviewed | Decisions and local verification |
|---|---:|---:|---|
| Julia | 139 | 139 | [Items](test-audit/julia.tsv) grouped by the eight scheduler tags and [nested sets](test-audit/julia-sets.tsv) |
| Rust | 114 | 112 | [Unit, build-policy and process cases](test-audit/rust.tsv) including the child launched by the queue test |
| Julia-backed Python | 33 | 53 | [Python register](test-audit/python.tsv), suite `wrapper` |
| Standalone Python | 974 | 1,000 | Same register, suite `standalone`, including parameter IDs |
| Validation and release tools | 122 | 155 | Same register, suite `tooling`, plus [unittest subtests](test-audit/unittest-subtests.tsv) |

**Reading the decisions.** Keep means the case body and identity
remain, including cases that use a strengthened shared fixture.
Improve records a change to an existing case. Add records a new
identity with no predecessor. Revise retains a requirement under a
different identifier. Consolidate folds more than one check into a
survivor. Split separates requirements that previously shared one
test. A source case can occur more than once when its assertions
are now checked in different places.
The [body and parameter comparison](#2026-12-30--repeated-bodies-and-parameter-values)
explains why two identical method bodies both remain.
The transition table maps all 103 retired identifiers
and the split in 127 rows. Its Rust names include the module path. The Python
names start at the package's `tests/` directory and retain parameters.

| Decision on current cases | Count |
|---|---:|
| Keep | 229 |
| Improve | 1,044 |
| Add | 66 |
| Revise | 107 |
| Consolidate | 12 |
| Split | 1 |

**Counting.** The Julia item columns include every descendant.
The 2,792 nested rows cover all four configurations together.
Each row counts direct assertions only. Join on source and item for
the decision. The occurrence distinguishes repeated names. A zero can
denote a container. The two empty `Package` leaves are the manifest
test's discovery calls for the two roots. Both reject all test bodies
to prevent recursion. A dash denotes a configuration where the path
did not run. Julia's text summary groups skips with broken assertions.
The TOML inventory separates them. The `cpu` columns record the
full native gate. `cuda` records the required device run. `threads`
records the four-thread Julia callback check. `absent` records all
eight groups in an isolated copy without the release library.
All 715 Python subtests inherit their method's review. They are
counted within that method.

**Other checks.** The [53 complete demonstrations](test-audit/examples.tsv)
also appear in the [nested syntax checks](#2026-12-30--full-example-inventory).
Ten include a shortened numerical run. The
[147 numerical comparisons](test-audit/fixtures.tsv)
give each benchmark workload and size its own decision, including
exclusions. The `checks` column lists the failed limits or reason
for an unsupported case. These tables, the
[documentation examples](#2026-12-29--executable-module-documentation),
[benchmark controls](#2026-12-29--criterion-benchmarks-and-symbolic-references),
[upstream controls](#2026-12-29--cpu-benchmark-and-upstream-controls),
[wheel examples](#2026-12-29--offline-examples-and-inventory-safeguards)
and [helper checks](#2026-12-30--shared-helpers-and-independent-runners)
are separate from the 1,459 runner identities.

See the [final checks](#2026-12-30--final-test-audit-reconciliation)
for local results and the [four Python versions](#2026-12-30--standalone-wheels-on-four-python-versions)
for the standalone wheel comparison.
The [backlog](BACKLOG.md#findings-from-the-test-audit) tracks the
product findings separately.

## Detailed entries

Copy this template for each finding. Link it from the register. Record
additional runs under the same case ID so a later reviewer can follow fixes.

```markdown
### YYYY-MM-DD — case ID
- Reviewer, revision and configuration —
- Requirement, oracle and failure control —
- Setup, fixtures, discovery and teardown —
- Test practices and unique coverage —
- Decision, changes and related case IDs —
- Before/after commands, results and evidence —
- Remaining gaps, owner and next check —
```

## Audit run beginning 2026-12-26 UTC

Codex reviewed the local working tree described above. Paths below are
relative to the repository. Local evidence lives under
`o=.rust_test_logs/test-audit-20261226`. The starting diff, status and
audit log are preserved as `before.patch`, `before.txt` and `start.md`.
The file `$o/path` points to temporary builds and a writable Julia depot.
Dates in this run use UTC. See [the design](native-port/PLANS.md#66-repository-test-audit-2026-12-26-utc).

### Discovery baseline

- The CPU release Cargo listing (`cargo test --release --locked -- --list`
  with `AMALTHEA_CUDA_BUILD=off` and empty Rust flags in each crate)
  contains 107 unit tests, five build-policy tests and two process tests.
  There are no Rust doc tests or extension crate test functions. See
  `amalthea-before-list.log` and `python-native-before-list.log`.
- Pytest collection found 33 wrapper and 974 standalone cases in
  `wrapper-before-list.log` and `native-before-list.log`. Collection used
  the wrapper source with the local virtual environment and the §65
  source-wheel environment for the independent standalone suite.
- `.venv/bin/python -m unittest discover -v -s test` passed 122 tooling
  cases (`tooling-before-venv.log`). The default Python lacks NumPy and
  failed to import the performance module (`tooling-before.log`).
- TestItemRunner's real filter hook and the scheduler agreed before and
  after the runner changes. All 139 group/file/name triples appear once.
  `serial.jl` and `serial-after.jl` collect metadata while rejecting the
  bodies. `parity.py` expands file-wide keys and checks multiplicity.
  See `serial-{before,after}.tsv`. The eight timing manifests have 134
  keys, all current. Five extra items share legacy whole-file estimates.

### 2026-12-26 — Scheduling and gate orchestration

The entries here cover every method in the named classes, including
subtests. Named variants below use the method name without the `test_`
prefix. The baseline is the discovery run above.

| Cases or fixture | Decision and evidence |
|---|---|
| `test/test_test_manifest.jl` and `test/runtests.jl` | Improve. Replace the parallel regex replica with TestItemRunner discovery without recursive execution. Require unique names, one maintained group per item, nonempty groups and distinct schedule entries. Keep CRLF, CI group, secondary root and timing checks. Fold the second identical Rust discovery call into that group's parity check. A missing serial group now fails. |
| `test/run_group_bucket.jl` | Improve. Require nonempty unique specifications and a match for every file or exact item after tag filtering. Keep whole-file keys and the secondary-root prefix. An unmatched file alongside a real item previously passed 427 assertions and returned zero (`missing-before.log`). The corrected mixed bucket lists both missing file and missing name and exits 1 (`mixed.log`). The valid manifest alone passes 425/425 (`valid.log`). Unknown serial tag exits 1 (`no-group.log`). |
| `test/test_parallel_group_tests.py` — SchedulerTests | Improve. Preserve serial preflight ordering and failures, bounded live output, UTF-8 and cp1252 output, UTF-8 declarations, split timing estimates, distinct safe log names and batch budget. Replace fixed heartbeat sleep with an event and bounded wait. Replace the seven-item assumption with two same-name temporary files in distinct roots and tagged Unicode items. Keep the real inventory check in Julia. Check native paths for coverage flags, all LPT assignments and exact fixture loads. Require a valid report before overwriting timings even on exit 0. |
| SchedulerTests — new summary, incomplete report and missing group cases | Add. Test ANSI output with an inner summary, Broken-only counts, Fail/Error columns, truncated, negative, empty and inconsistent counts, plus empty and partially valid group selections. `run_full_gate.py` and `parallel_group_tests.py` now fail these invalid runs. `parallel_rust_tests.py` delegates to the same worker logic. |
| `test/test_validate.py` — ValidationTests | Improve. Compare the actual launched worker arguments, working directory and environment to the record using an independent 12-core/four-worker example. Require the real fixture digest, ordered gates and exact stop point after failure or interrupt. Use platform-native path parts for HDF5. Keep invalid CLI combinations, group normalization, CUDA inclusion, sanitized environment, repeated runs in new directories, continuation after Cargo/HDF5 failures, empty inventory and missing library controls. Mocks stay scoped to simulated subprocesses with temporary artifacts. The local gate tests actual loading separately. |

**Verification.** `python3 test/test_parallel_group_tests.py -v` exposed
nine failures and one error on the prior implementation, then passed
17/17 (`red-scheduler.log`, `green-scheduler.log`).
`python3 test/run_full_gate.py --groups unknown-test` changed from exit 0
to 1 (`before-empty.log`, `after-empty.log`).
`python3 test/test_validate.py -v` passed 11/11 (`validate-units.log`).

### 2026-12-26 — Validation and release tooling

All variants of the following unittest classes use local fixtures. The
suite exercises verification logic. It makes no claim of new platform
runs, downloads, releases or benchmark speedups.

| Cases under `test/` | Decision, controls and coverage |
|---|---|
| `test_benchmark_guard.py` (3) | Keep old/new invalid samples, ratio direction, actual historical alert and metric mismatch. Improve with the adjacent float above 1.50 and invalid names on both sides. Reject non-string or blank metric labels. |
| `test_python_performance.py` (6) | Keep stable sample floor, variance and invalid timings, Fortran-shaped complex field with modified bytes, inadmissible results, raw timing recomputation and diagnostic labels. Improve the relative norm test with a complex 4/3 reference, invalid right side and empty arrays. Reject empty comparisons and wheels lacking the package. Retain a changed installed file as an independent control. |
| `test_apple_diagnostic.py` (5) | Keep native hardware, dry-run, missing lever, topology, thread count and real non-Apple refusal with diagnostic retention. Improve both lever checks with negative and nonfinite errors, portable thread/time booleans and maximum errors. JSON booleans previously counted as numbers. |
| `test_glibc228_validation.py` (5) | Keep vendor architecture/version, in-image absolute link, forbidden entries and missing sandbox refusal. Check exact read-only versus writable bind pairs for the synthetic root, interpreter, wheels, work and evidence. |
| `test_glibc228_release.py` (17) | Improve transport by unpacking the reconstructed archive and comparing every original byte. Check ordered chunks including the short tail and isolate GitHub output in a temporary file. Keep wrong manifest, external link, chunk limit, skipped job, artifact revision, candidate tag/cleanliness, explicit run and reference selectors, relocation refusal, normalized sdist metadata, interpreter defaults and exact patches, unknown versions, wrong CLI candidate, binary dependency recipe, local size/hash controls. Mocks stop before network or real workflow actions. |
| `test_python_native_validation.py` (23) | Keep fixture hash/newline, changed source and data, missing/empty/extra files, export state on failure, existing output refusal, thermodynamics, environment append and newline safety, real subprocess argument and missing executable checks. Verify all six Julia oracle toggles, UTF-8 consumers and reject duplicate families. Require named distinct pytest cases with consistent suite counts. Keep platform/free-threaded rejection, source exclusions, missing engine, incomplete build and unavailable Linux/Windows isolation. Match the specific archive rejection so a later incomplete-source error cannot pass. Exercise two extensions and reset to a valid wheel before changing the tag. |
| `test_wheel_collection.py` (8) | Preserve platform-specific paths and line endings, empty selection rejection, host/revision/source/oracle mismatches, missing artifacts, offline checks and reporting of unaffected cells. Replace tiny failure fixtures with full-size reports containing a single failure, skip or error. A short all-pass report now has a matching short summary, isolating the minimum-count rule. |
| `test_release.py` — ReleaseChecks (10) | Keep real release version, required job matrix, revision/event/status, newest run, timeout, documentation and test workflows, checksums, corrupt metadata before copy, stage preservation, missing/extra/symlink assets and provenance. Verify each temporary metadata tree passes before changing one input. |
| `test_release.py` — GlibcReleaseChecks (14) | Keep relocated four-version fixture with read-only snapshots, build/gate/source identity, altered release bytes, metadata despite matching hashes, duplicate members, damaged compression, actual probe versus report, numerical reports, all 17 examples, command records and CLI overwrite refusal. Rebind fixture hashes for build mutations so the content guard must reject them. Give truncated reports a named case when testing the numerical minimum. |
| `test_verify_release_assets.py` (6) | Keep substitutions in producer and downloaded bytes, duplicate checksums, symlink, missing assets, wrong run and oracle. Recompute the entire 26-file hash map. Snapshot actual receipt inputs as well as their generator and compare every relocated build and gate. |

**Verification.** `.venv/bin/python -m unittest discover -s test -v` passed
125/125 (`green-tooling.log`). The first pass with new assertions failed
14 subcases (`red-tooling.log`), including a path-versus-string mistake
in the new tar comparison. Fixed that fixture and the exposed acceptance
gaps. The ordinary workflow now selects the four previously omitted
tooling files. Three run with the standard-library checks and the NumPy
performance tests run with the wrapper. No hosted jobs were launched.

### 2026-12-26 — Julia-backed Python wrapper

All six files under `python/tests/` reviewed. See `wrapper-before-list.log`
and `wrapper.xml` for original and surviving pytest identities.

| Case or fixture | Decision and regression control |
|---|---|
| `conftest.py` and `test_init.py` | Replace shared Julia doubles with an opt-in per-test boundary. Leave real translation, output conversion and integrations intact. Exercise lazy initialization with and without an explicit Julia executable, the development path and UUID, version requirement and caching. Restore modules, environment and globals with monkeypatch. |
| `test_python_api.py` | Merge the four ASCII/Unicode capillary and GNLSE shape-only checks with both dispatch checks from `test_init.py` into `test_forwarding`. Assert the exact positional arguments, gas Symbol, tuple conversion, canonical keywords and identity of the wrapped return. Keep the two no-conversion cases as `test_no_conversion` and both duplicate checks as `test_duplicate_kwargs` with no engine calls. Actual array shape and dtype are checked in the real integrations. |
| `test_kwargs.py` | Replace tests of a mocked converter with seven alias families, seven Symbol keywords, untouched values, list and tuple modes with a numeric entry, and both orders of λ0 plus duration collisions in `test_translate_kwargs_duplicate`. |
| `test_output.py` | Combine dictionary and memory key branches with abstract output in `test_keys`, membership with nested wrapper identity in `test_nested_wrapping_and_membership`, and the two no-match cases in `test_unrecognized_type`. Preserve the missing key and its cause. Check complex array values, borrowed HDF5 file/group handles and owned file closure even on exception. |
| `test_integration_guard.py` | Keep all six outcomes. Missing, empty, 0, true and yes allow a local skip. Exactly 1 fails when the backend cannot load. |
| `test_integration.py` | Improve all four cases. Check the Julia package and shared library paths, reset the stepper hook and require native CPU dispatch, deterministic finite complex fields, nonzero evolution and all five save positions. Compare capillary file data after reopening exactly and against memory to relative 1e-6. The invalid gas previously failed for omitted grid keywords (`gas-error.log`). Supply the complete input and require the offending gas in a Julia exception. |

**Verified.** Local Python 3.14 virtual environment, single-threaded Julia
1.12.6, checkout project and local release library, GPU disabled,
`AMALTHEA_REQUIRE_INTEGRATION=1`. With the checkout on `PYTHONPATH`,
`.venv/bin/python -m pytest python/tests/ -v -s` passed 33/33 before and
53/53 after (`wrapper-before.log`, `wrapper-final.log`). The workflow's
combined selection passed 87 cases and 29 subtests in `wrapper-after.log`.
Deleting the lambda0 alias and bypassing Symbol conversion in a disposable
package copy failed 14 of 27 translator/API cases (`alias-control.log`).

### 2026-12-26 — HDF5 overwrite reproducers

[Open product finding](BACKLOG.md#hdf5-overwrite-behavior) from reviewing
`test_output.jl` and `test_utils.jl`. Verified on local Julia with
`julia --startup-file=no --project "$b/overwrite.jl"` (`overwrite.log`).
Two independent defects are visible with scalar values of the same type
and shape. The warning promises refusal, but both output calls replace 1
with 2. The utility throws “object already exists” and retains 1 despite
explicit force. Preserve these controls separately from the passing
suite until the product policy is resolved. No expected failure or
weakened assertion has been added to the gate.

```julia
using Amalthea
mktempdir() do dir
    for mode in (:key,:dict)
        out=Output.HDF5Output(joinpath(dir,string(mode)*".h5"),0,1,3)
        add(value)= mode==:key ? out("exists",value) : out(Dict("exists"=>value))
        add(1.0)
        add(2.0)
        @show mode out["exists"]
    end
    path=joinpath(dir,"save.h5")
    Utils.save_dict_h5(path, Dict("x"=>1.0))
    try
        Utils.save_dict_h5(path, Dict("x"=>2.0);force=true)
    catch e
        @show e
    end
    @show Utils.load_dict_h5(path)
end
```

### 2026-12-26 — Julia baseline and focused command convention

CPU checkout release library, Julia 1.12.6, writable first depot, FFTW
estimate mode. `python3 test/validate.py --groups physics rust sim-interface sim-multimode sim-propagation fields examples --max-workers 3 --log-dir "$o/baseline"`
passed. `baseline/*/julia-tests.log` records physics 2,028, rust 43,134
plus 11 skips, interface 314, multimode 41 plus one skip, propagation 48,
fields 451 and examples 20. Separately
`LUNA_TEST_GROUP=io julia --startup-file=no --project test/runtests.jl`
passed 2,385 assertions in an isolated home with local worker access
(`io-before/serial.log`). Use these starting counts and the original
identities for comparison. Assertion counts can decrease on consolidation.

Unless specified, focused Julia checks below use
`LUNA_BUCKET_TAG=TAG LUNA_BUCKET_ITEMS=ITEMS julia --startup-file=no --project test/run_group_bucket.jl`
with one thread, GPU off and newline-separated file names for the indicated
group. All mention of validation in this log refers to local execution.
Use the full gate for final coverage across buckets.

### 2026-12-26 — I/O and shared fixtures

| File and cases | Decision and failure the test protects against |
|---|---|
| `test_output.jl`, Output | Merge HDF5 and Memory round trips while retaining direct data and public reads. Distinct real and imaginary parts, times, axes and statistics detect repeated frames and transposes. Verify the overwritten value, metadata and source contents including the explicit revision. Preserve duplicate refusal for Memory. Track [HDF5 duplicates separately](#2026-12-26--hdf5-overwrite-reproducers). Check saved values as well as positions for always, every second point, grid interpolation, custom condition and HDF5. |
| Same, HDF5 vs Memory, Continuing | Merge raw compressed/uncompressed checks and the repeated six slice selectors for both readers. Inspect actual filters in place of a file-size ordering that accepted identical files. Replace a third raw read with the read-only API, three forbidden calls and byte equality. Keep processing selection at the endpoint. Replace the fixed home path with private files. Require the planned interruption, a partial checkpoint, unchanged bytes after absent/wrong keys and changed inputs, and compare every frequency and all 51 planes plus energy, central frequency and metadata. |
| Same, HDF5 propagation identity | Keep identical restart, changed energy, pressure, length, save count, missing identity, scan shape/values and byte-preservation checks. Fresh runs change the field by 6.07, 0.766 and 0.630 in relative norm. The full resumed intensity error was 3.80e-11 against 1e-7. Both items passed 121 assertions (`output-1.log`). |
| `test_scan_arguments.jl` | Keep constructor defaults, explicit execution, repeated CLI use, change of executor, caller-owned arrays, empty vector and separate notebook module in absent, uninitialized, false and active states. The original ARGS are restored in a finally block. |
| `test_scans.jl`, chunking, CLI, range | Check exact round-robin contents for 5:11:896 by 1:24 and empty input. Keep all four short flags and explicit local override. Check index/value pairs outside swallowed callback errors. Restore ARGS, remove random waits and retain the non-one-based range return test. |
| Same, scansave and ScanHDF5Output | Scope the working directory to a temporary tree. Remove the catch-all around the collected file. Check every 8×6 payload, length, vector and matrix padding, keyword and source script. For all 5×3 per-point files require exact names, per-point metadata, interpolated values and processing order. |
| Same, multi-process and filename tests | Combine normal/error worker fixtures and both sequential exec cases, retaining two starts of four workers per session and both two-worker outcomes. Verify attempts, exact completions, failure at index 16, queue deletion, file names and no leaked workers. Keep the existing local-only larger lifecycle selection visible as a skip on hosted runs. Consolidate automatic and manual naming under one fixture, requiring the full name sequence. All 2,439 assertions passed (`scans-1.log`). |
| `test_queueexec_concurrency.jl` | Keep topology defaults, invalid count, concurrent scans and failure cleanup. Observe the queue before callbacks, including failed state 3. Separate attempts from completed resident steps, verify endpoint and field, Julia and FFTW counts and unique result files. A silent retry or solver exception now fails. Intentional failures at 2 and 3 were observed. All 16 assertions passed (`queue-1.log`). |
| `test_stats.jl`, `test_mixtures.jl` | Improve HE₁₁ axis normalization with the Bessel integral, quadrature bound and nonempty positive power. Compare refractivity for all 16 gases × 4 pressures × 4 wavelengths × 4 density splits by both pressure and density paths. Check all 201 saves and nontrivial evolution. Maximum local discrepancies were zero for all 1,024 splits and the split argon trajectory (`mixture-control.log`, `stats-mixtures.log`, 2,313 assertions). |
| `test_scan_native_write.jl` (rust) | Keep asymmetric complex payload, raw layout, finished reader and lock creation. Require custom names for both axes with no default datasets, a native error and no file on shape mismatch. Record unavailable library as a skip. |
| `test_native_fftw_wisdom.jl` (rust) | Replace deletion of the user's native cache with Scratch's temporary root. Retain CPU selection, disabled and enabled persistence, check nonempty exports, actual accepted steps and equivalent fields on repeated construction. Both rust files passed 45 assertions (`wisdom-scan.log`). |
| `test_utils.jl` (fields) | Private HDF5 directory, nested complex and BitArray contents, empty-array representation of nothing, duplicate errors, replacement via rmold, named tuple and missing path. Merge digit cases and check inverse mapping and negative sign. Replace a real sleep and loose regex with exact milliseconds, retain all date boundaries and add zero and 59.999 seconds. Passed 49 assertions (`utils.log`). |
| `test_vectorplasma.jl` | Replace two input-only assertions with a shared scalar/vector solver. Preserve the initial spectrum to 1e-13 and check finite fields and summed modal intensity over 11 saves through 50 mm at 0° and 45°. Removing ADK changes the spectrum by 0.259 at 15 mm. The maximum errors over all saves were 2.94e-13 and 4.45e-13 against 1e-6. All 13 assertions passed (`plasma-all.log`). |

**Plasma control.** Initial 50 mm endpoint comparisons failed at 2.02e-3
and 2.28e-5 with the default adaptive settings (`vector-plasma.log`).
Tighter transverse quadrature alone did not resolve the disagreement.
Capping the step at 50 μm reduced both to about 3e-6. Setting solver
rtol to 1e-8 and transverse rtol to 1e-6 gave 2,105 steps for all
three rotations and agreement throughout (`plasma-compare.log`).
Keep the tighter integration and the complete trajectory. The 15 mm
diagnostic (`plasma-short.log`, `plasma-probe.log`) confirms that the
feature is measurable before the onset of step sensitivity.

### 2026-12-26 — Fields, noise and processing

| File and cases | Decision and evidence |
|---|---|
| `test_fields.jl`, Pulse properties and CEO | Merge Wavelength, Energy, Duration, Position and zero CEO setup for real/envelope and Gaussian/sech. Keep 800 and 320 nm peaks, inverse-transform energy and all three original duration bounds. Check spectral energy too. The purported nonzero delay repeated the identical +5 fs case four times. Retain +5 fs, add zero and −5 fs, check nearest sample and moment. For each of the ten positive offsets, zero and a negative offset, require the correct signed carrier shift and complex spectral phase. Absolute value previously hid a sign reversal. |
| Same, CW and Propagation | Keep CW seeds 0 and 1:5, average power, coherence, shape, ensemble spectral width and fluctuation diversity. Remove repeated sorting. Keep group delay, analytic √2 broadening, arbitrary mode, loss, glass, PC70 and ThorlabsUMC. Require a measurable shift of the Gabor centroids for chirp direction. Retain GDD recovery for 1:10 reflections, merge PC147, PC1611, PC1821 at 15 fs and HD120, HD59 at 50 fs, and keep forward and reverse propagation for every gas. |
| Same, Compression, Gaussian beam, DataField, CEP, radial and 3D | Consolidate short and long GDD, third order and silica, requiring initial broadening, correct inverse coefficients and recovered duration. Keep all eight mode overlaps and both Rayleigh offsets. Remove unused appended noise objects and check modal IDs. Use a true child path for the tabulated field, keep readback, width and delay. Keep single, modal and four-save CEP optimization and test actual rotated and zero fields. Keep both independent Gaussian diffraction radius references. All 269 passed (`fields-1.log`). |
| `test_noise.jl` | Merge real and envelope generation, ShotNoise and both three-mode checks. Verify photon energy per occupied bin independently using Parseval and both FFT conventions, zeros off-band and distinct phases for every pair. Exercise seeded reproductions, different seeds and an unseeded shape check. Test the actual default, true, false and :input for both grids, one/two modes and GNLSE. Retain invalid and withdrawn symbols and require the low-level withdrawal diagnostic. |
| `test_gradient.jl`, both items | Keep three segments with ten pressure-law samples each. Merge the repeated field/envelope constant and flat gradient setup, retaining both pressure constructors, all 201 planes, actual evolution and the historical high-precision derivative regression. Both relative errors were 1.332e-4 on the field grid (1e-3 bound) and 1.146e-14 on the envelope (1e-7). Keep mode, polarisation and five-position spline sharing, fresh fill, supplied mode and fixed gas controls. Together with noise, 147 passed (`noise-gradient.log`). |
| `test_processing.jl` | Replace rounded peak power with the Gaussian integral. Merge duplicate real/envelope arrival and resolution blocks while preserving scalar and reversed pairs, both bands, peak, moment, bad method, wavelength and frequency integrals and all six resolutions per grid. Keep Gaussian and sech autocorrelation, two coherence references and four PeakWindow uses. Require all 24 scan files, every pressure column, finite power, ordered z histories, index-dependent strings, identical sliced outputs and seeded-free pulse inputs. Verify both populated and both dark modes in the peak-power sum. |
| `test_processing_math.jl` and `test_spectral_phase_api.jl` | Keep independent phase and time-bandwidth oracles distinct from dispatch, alias, slicing and no-mutation contracts. Real/complex impulse errors were 2.16e-14 while the old expression varied by 201/396 radians. Keep non-grid delay, sparse support, analytic chirp, weights 0.5/2 and three sum selections. Modal time-bandwidth relative error 3.42e-5 against 2e-4. |
| `test_tools.jl` | Keep Pufe and backup zero-dispersion references. Use analytic dispersion/nonlinear lengths and widths for both pulse shapes. Keep independent peak power, shape forwarding, default and invalid shape. Keep helium inverse pressure, both argon roots and residuals, high pressures and empty ranges, crossing modes, two roots, domain error, pole and NaN controls. These four processing/tool files passed 149 assertions (`processing-tools.log`). |

### 2026-12-26 — I/O scheduling and multimode

The local I/O run measured all eight items, including both output items
separately. Used `python3 test/parallel_group_tests.py --group io --max-workers 3 --update-timings-only`
with host loopback and the CPU library. See `io-timed.log`, `io-timed/` and
`io-sets/`. Updated `test/io_test_timings.txt` to include the complete
plasma run (462.3 s under concurrent load). These are scheduling costs.

| Item, helper and variants | Decision and evidence |
|---|---|
| `test_multimode.jl` | Share one HE₁₁ reference for radial and full projection, require all 201 saves and spectral broadening. Retain both geometries (relative differences 4.257e-4 and 4.266e-4 below 0.003). Keep the independent LP₁₁ vs TM₀₁ area factor 2/3 and require nonlinear action (2.326e-4 difference below 0.0006). Retain bare, tuple and named inputs with energy and unoccupied mode checks. Keep the symmetry-forbidden coupling bound and require finite, nonzero allowed-mode output. Passed 19/19 in `multimode-1.log`. |
| `test_polarisation_env.jl`, `test_polarisation_field.jl`, `modal_polarisation.jl` | Replace repeated setup with a fresh solve per orientation, using envelope Kerr for complex fields. Keep both HE₁₁ rotations and real LP₁₁ ±π/4, separate input components and both statistics selectors. Check input energies, every save, a changing spectrum, summed intensity, peak intensity, radial width and total energy. Maximum spectral discrepancy 1.901e-14 below 1.07e-12. Passed 33/33 in `rotations-1.log`. |
| `test_polarisation.jl` | Keep horizontal, quarter-wave 0 and ±π/4, half-wave 0, π/4 and ±π/8, both senses of circularity, polarizer transmission and normalized Stokes. Add independent ellipse lengths and handedness at π/8 to angle and eccentricity checks. |
| `test_transmodal_vector_plasma.jl` | Keep mismatch type and message, full two-polarisation projection and the difference from a pure Kerr control above 1e-8. This distinguishes zero plasma from a finite Kerr result. |
| `test_transmodal_julia_threading.jl` | Keep exact sequential vs four-thread output and four GC repeats. Use sentinel buffers and check the 17 interior evaluations plus excluded endpoints. Exercise the stateful closure and all five plasma scratch arrays, including the original, and verify that zero rate recovers Kerr. Keep the visible skip below four threads. These three files passed 49/49 with `JULIA_NUM_THREADS=4` in `threaded-1.log` and `threads4/`. |

### 2026-12-26 — Propagated pulse reproducer

Product issue, preserved separately from the green suite. With
`using Amalthea`, execute the body once per polarisation with a fresh pulse.

```julia
pulse = Pulses.GaussPulse(; λ0=800e-9, energy=1e-12, τfwhm=10e-15, polarisation=pol,
                          propagator=(field, grid) -> (field .*= 2))
field, grid = Interface.prop_capillary_args(100e-6, 0.1, :He, 1;
    λ0=800e-9, λlims=(200e-9, 4e-6), trange=250e-15,
    pulses=pulse, shotnoise=false, plasma=false)
Processing.energy(grid, field)
```

Linear input gives 4 pJ. With `:circular` and `0.5`, setup raises
`FieldError` reading `λ0` on a `Fields.PropagatedField` in
`src/Interface.jl` before the propagator runs. See `elliptical.log` and the
[product follow-up](BACKLOG.md#propagators-on-circular-and-elliptical-pulses).

### 2026-12-26 — Propagation

| File and case | Decision and evidence |
|---|---|
| `test_gnlse.jl`, Gnlse | Keep the N=4 two-period time and frequency recurrence, add endpoint positions and >10% intermediate change to reject a frozen solution. Retain the independent N=1 90-period Raman goldens, require a red shift >10% and scope the logger. |
| Same, instantaneous Kerr phase | Keep Julia and native × default, zero and 0.4 delayed fractions. Verify a fresh stepper, one-step and full complex phase at saves 2 and 101. A wrong fraction changes the prediction by >1e-4. Maximum relative errors 3.63e-16 and 8.68e-15. Both GNLSE items passed 37 assertions. |
| `test_linearprop.jl` | Disable shot noise, retain 3 m group-delay dispersion and loss, check correct starting energy and require both width and transmission to change more than the 1% bound. Five passed. |
| `test_raman.jl` | Retain causality, normalization and N₂ vibrational gain on both grids plus H₂ vibration and rotation on the envelope. Initialize the additive response buffer, check finite nonzero response, positive gain, correct zero-padding frequency and quadrature error. All 17 passed. |
| `test_kerr.jl` | Keep both suppressed-harmonic implementations. Check sign and amplitude against the cubic response and the 3:1 fundamental to third-harmonic ratio. The first new oracle truncated unequal tails (0.334374). Splitting at twice the carrier restored 1/3 within 1e-12. Nine passed. |
| `test_full_freespace.jl` | Keep both Cartesian cuts with independent gas-corrected width, norm and maximum error. Check broadening exceeds 2× and distinguish both cuts from unchanged input. Seven passed. |
| `test_radial.jl` | Keep the 201-save 0.6 m trajectory, private PPT cache and endpoint bound. Add input and both quarter planes, including a control against no diffraction. Initial 128-point 4 mm grid missed the 1.5e-4 peak bound at plane 51 (1.779e-4). At 192 points it gave 6.176e-6, then 240 points at 5 mm and 288 at 6 mm gave 6.032e-6 and 6.002e-6. Retain 240 and transform just the carrier slice. Worst peak error 8.724e-6 across the four measured planes. Ten passed. |

Focused evidence in `propagation-1.log` (79 pass and the two new oracle
failures), `diffraction-2.log` (21 pass, one radial failure),
`radial-probe.log` (resolution study) and `radial-3.log` (10/10). The
[grid decision](native-port/PLANS.md#radial-grid-convergence) preserves the
original tolerance.

### 2026-12-26 — Interface and aliases

Used the CPU bucket environment and
`python3 test/parallel_group_tests.py --group sim-interface --max-workers 3 --update-timings-only`.
The eight separate timing logs and nested reports are in `interface-timed/`
and `interface-timed-sets/`. Passed 638 assertions. Updated
`test/sim_interface_test_timings.txt`. Scoped all seven loggers in
`test_interface.jl`. The source table below identifies the survivors.

| Item | Decision and evidence |
|---|---|
| Polarisation and pulse power | Keep linear single and four-mode, x/y, circular and both handedness comparisons. Replace four identical elliptical calls with actual :HE11, :HE12, 1 and 2 selections. Check both populated energies and all dark modes. Keep Gaussian and sech × linear/circular × all four modes, including Gaussian chirp, with analytic area, GDD and input energy. 96 passed. |
| Modal pulse inputs | Merge two identical higher-mode sweeps. Use an erroring top-level propagator on representative explicit pulses to prove it is ignored. Keep average HE11, HE12, TE01, TE02 and TM01, both polarizations of each HE11–14 and HE21–24 and linear TE01–04 and TM01–04. Check all slots. Retain all 16 two-colour ordered pairs, coincident sums and separated widths. Correct the second pulse width to the first save. 74 passed. |
| Propagators and Gaussian beam pulses | Retain pulse-level and top-level functions vs Taylor phase. Require exactly one call, broadened width, equal complex input and correct energy. Use bounded radial quadrature and analytic norms, verify signed amplitudes, and check 16 modes each for linear, circular and delayed pair. 93 passed. |
| Defaults | Replace `@test true` and the silent Air omission with two specific Air errors and 15 gases on each grid. Require correct plasma and Raman selection, grid, all 51 saves, finite evolving fields and starting energy. 272 passed. |
| LunaPulse | Keep single and four-mode regridding, total and relative energies, uniform and mode-dependent scaling. Use four distinct nonzero launched energies. Match the missing-mode diagnostic for fewer and different modes. Verify extra dark modes, additional Gaussian, finite beam coupling and a second prior stage by mode. 18 passed. |
| Temperature | Share the 300 K repeat and 400 K control for helium and H₂. Require identical input and a measurable output difference. Isolate Raman by holding field and density fixed, checking repeatability, finiteness and change. Nine passed. |
| Non-Marcatili modes | Keep Zeisberger, Vincetti and accelerated step-index modes. Explicit CPU resident request, fresh dispatch observation, exact two-dimensional shape, finite evolution and specific vector error. 13 passed. |
| `test_greek_aliases.jl` | Retain simulation and pulse equivalence, check half-maximum at 5 fs and all 17 spellings for seven keys, canonical collisions in both orders, alias pairs and unrelated passthrough. 63 passed. |

The separate pulse reproducer also repeated with the exact code above
in `elliptical-2.log`.

### 2026-12-26 — Odd frequency reproducer

With `using Amalthea, FFTW` set `x = collect(0.:10.)` and compare
`Maths.fftfreq(x)` against `2π*fftshift(fftfreq(length(x)))`.
Maximum absolute error 0.2855993321445267 rad per unit, half a bin.
The central entry is negative instead of zero. The real transform and
even-length checks are independent. `odd-frequency.log` records both
vectors. See the [follow-up](BACKLOG.md#odd-length-frequency-bins).


### 2026-12-26 — Material file reproducer

The new file-entry probe failed before loading either valid material
on Julia 1.12.6. The filename method calls `Base.TOML.parsefile`,
which is undefined. The original keyword registration cases still run.
Keep this independent product reproducer in a fresh Julia process until
the [file-loading follow-up](BACKLOG.md#material-file-loading) is resolved.
See `materials-1.log`.

```julia
using Amalthea, Test
mktempdir() do dir
    path = joinpath(dir, "materials.toml")
    write(path, """
    [FromFile]
    B = [1.25]
    C = [0.0]
    type = "glass"
    n2 = 1.4e-20
    [FileGas]
    B = [0.0001]
    C = [0.0]
    ionisation_potential_eV = 12.5
    quantum_numbers = [2, 1, 1]
    """)
    PhysData.register_material!(path)
    @test PhysData.ref_index(:FromFile, 800e-9) ≈ 1.5
    @test PhysData.n2(:FromFile) == 1.4e-20
    @test PhysData.ionisation_potential(:FileGas; unit=:eV) == 12.5
    @test PhysData.quantum_numbers(:FileGas) == (2, 1, 1)
end
```

### 2026-12-26 — Mathematical methods and grids

| File and cases | Decision and evidence |
|---|---|
| `test_maths.jl`, Spline query history, Derivatives, level crossings, Moments | Keep both out-of-order histories and the 300 nm cladding regression, polynomial orders 1–3, fifth exponential derivative, symmetric zero, five widths, both dimensions and their failure cases. Separate the crossing error cases and require the specific diagnostics. |
| Same, Fourier, integration, series and windows | Keep analytic real-signal recovery, planned in-place and allocating Hilbert, even Nyquist and highest odd harmonic, add pure DC and all intermediate Nyquist cosine samples. Keep 4× real/complex oversampling, vector and two-column sine primitives, accelerated exponential/geometric/√2 and plain sum. Add taper monotonicity, exact edges and half-height transitions. |
| Same, widths, splines and argument validation | Keep single, two-peak and 10,000-burst widths, both directions, ten widths without zip truncation and error diagnostics. Use local RNGs for bursts and ten shuffles. Keep fresh, reversed and extrapolated lookup. Replace one-sided maximum errors by two-sided errors for cubic and B-spline values and derivatives (real, complex, orders 1–5, analytic and finite differences). The direct and finite-difference endpoint slopes overshoot by 2.8212e-6. Keep the original signed upper bound of 2.1e-6, add a lower bound of −3e-6 and require 2.1e-6 absolute in the interior. Keep ordering, uniqueness, roots, bounds and Dierckx comparisons. |
| Same, random normals, linear interpolation, Gaussian area, peaks and FFT bins | Replace 130 million draws with four independent seeded checks of the defining affine map and moments within six standard errors. Keep all three parameter pairs, nonsquare tuple and default RNG. Keep interpolation/extrapolation, five even powers with both Gaussian conventions and all four peaks. Zero the transform input and require exactly four peaks. Keep both nonuniform failures, check even angular bins, odd spacing and both real spectra. See [odd offset](#2026-12-26--odd-frequency-reproducer). All 188 passed (`maths-2.log`, after two signed-slope discoveries in `maths-1.log`). |
| `test_grid.jl` | Consolidate real, envelope and THG temporal grids. Check every field after deep-copy serialization, angular axes against FFTW, oversampling, support, windows and three malformed lengths. Retain symmetric and rectangular free grids with exact axis order, independent radius and Fourier spacings. |
| `test_linops.jl` | Consolidate radial and Cartesian × real, envelope and THG, retaining both z positions. Pass the THG setting through the operator as well as the grid and test carrier phase. Require attenuation, finite writes and both complex components after resetting output. Keep fast and delegated paths for both β and operator over ten gradient positions with exact off-band values and actual change. Grid and operator checks passed 356/356 (`grid-linops-1.log`). |
| `test_dopri.jl` | Keep rational tableau, moment conditions, independent exponential orders, FSAL, quartic endpoint and explicit fourth-order candidate. Add exact nodes. Name plain/preconditioned × zero and nonzero linear Riccati tests, retaining repeated dense queries, restarts, rejected retries and endpoint and dense convergence. Require a rejected step to skip its callback. For public adaptive decay and oscillator, check exact output grids, shapes, accepted times, positive steps, interpolated endpoint and both signed components. Maximum errors 6.80e-12 and 4.72e-11 below 1e-9, replacing the loose 1e-2 checks. |
| `test_rk45.jl` | Protect the input from planner writes. Share the nonlinear operation, retain plain, constant and callable preconditioning through 501 saves over two soliton periods, verify exact initial state, intermediate evolution, final recovery, exact complex agreement for equivalent operators and agreement with the plain trajectory. Check ETA for negative, zero, minute/hour/day boundaries, maximum, overflow and nonfinite inputs. Both solver items passed 818 assertions (`rk-1.log`). |

### 2026-12-26 — Materials, ionisation and modes

| File and cases | Decision and evidence |
|---|---|
| `test_physdata.jl` | Retain unknown material, index and dispersion goldens, BK7 below resonance, QuanfuHe at reference, room and zero pressure, callable equivalence, χ₃ and n₂ broadcasts, pinned density data including temperature cases and three pressure scales. Require finite, physical glass and gas values, increasing refractivity at both wavelengths, explicit Air rejection, positive nonlinearities and increasing density splines for all 16 gases. 234 passed. |
| `test_simplefibre.jl` | Keep the 14 constructor/default and method assertions. Taylor factorial, loss conversion, area, complex index sign, β and two derivatives are independently specified. |
| `test_antiresonant.jl` | Correct broadcasting over two malformed coordinate vectors to 50 explicit pairs, including centre and wall. Keep both constructors, delegated normalization, wavelength sweep, zero, half, full and invalid loss, tube geometry, complex index, dimensions and the high-pressure loss regression. Check the chord equation and finite nonzero loss. 21 passed. |
| `test_dynamic_materials.jl` | Isolate and restore registry entries and cache. Retain helium and silica references and glass nonlinearity. Compare susceptibility per particle at 400/800/1030 nm, pressure inversion, vacuum, ionisation and quantum data, missing properties, energy, evolution and all 201 saves. 18 passed (`materials-2.log`). The preceding three files passed in `materials-1.log`. The separate [TOML probe](#2026-12-26--material-file-reproducer) failed and `applicable` confirms the documented positional named-tuple overload is absent (`explicit-modes.log`). |
| `test_ionisation.jl` | Retain ADK and PPT goldens, signed rates, 512-knot and accelerated comparisons. Replace a hand-written index that agreed only at knots with the actual selector and all 511 midpoints. Check low cutoff and high clamp. Keep independent cycle integration for He, Ar and Xe with a nonzero difference from peak rate. Share the five noble-gas option tests, verify actual defaults and changed LUT plus rate effect with caching and noise disabled. Include both preionisation endpoints, interior, negative, >1 and NaN with specific errors and zero-field controls. Passed 85/85 (`ionisation-1.log`). |
| `test_tapers.jl` | Share the solve fixture. Retain 10 cm mode-averaged and modal, 5 cm constant number and fixed callback. Check dispatch, saves and broadening. A straight 10 cm control changed the spectrum by 0.23377 vs 9.738e-4 error under 0.004. Fixed-radius difference 3.47e-15 below 1e-6. Passed 23/23 (`tapers-1.log`). |
| `mode_normalisation.jl`, `test_capillary.jl`, `test_rect_modes.jl` | Consolidate two copies of the area and normalization oracle. Keep HCubature for polar and Cubature for Cartesian. Use raw fields and bounded positive quadratic and quartic integrals. Keep all 64 HE and both TE/TM, all 36 rectangular pairs, three positions, one/two-axis tapers and constant cases. Check geometric scaling independently. Retain FEM loss, β and zero-dispersion, metadata, x/y and invalid polarisation, custom core and clipping. Keep reduced-model loss and radius scaling, three pressures across 128 wavelengths, both zero-dispersion goldens, area, symbolic derivatives 1–5 for reduced, full dielectric and metallic cladding, and negative order. Remove repeated 1-bar check. Use distinct modal columns and a sentinel for in-place projection, independent sum, axes, negative radius, wall and shape errors. Passed 768/768 (`norms-1.log`). |
| `test_modes.jl`, delegation, overlaps and orthogonality | Remove the identical repeated area and arbitrary index assertions. Keep overridden and delegated fields, direct and inverted α/β, specific errors, on/off mode projection, 128 Gaussian waists with peak efficiency, ten-mode energy, duplicate basis, opposite polarisation and mismatched limits. Share the two-colour and delayed input construction using analytic shapes. Check both recovered energies and complex spectra, regridded energies, widths, moments, peaks and temporal profiles. |
| Same, makemodes and spatial field | Replace repeated loops with ordered cardinality and component checks before comparing core, cladding and dispersion. Keep HE counts 1–8, four TM and four circular pairs. Fix low-level basis HE11/14/14/14 to four distinct HE modes. Verify gas warning and vacuum fallback. Disable noise. Use analytic Bessel integrals for HE11–16, centre, peak, fluence, oversampled field, all 16×8 scalar vs vector calls and boundary zeros. Passed 617/617 (`modes-1.log`). |

### 2026-12-26 — Explicit gas mode reconstruction

A fresh Julia process with `using Amalthea` can reproduce this separately.

```julia
mode = Dict("radius"=>[100e-6], "kind"=>["HE"], "n"=>[1], "m"=>[1],
            "model"=>["full"], "loss"=>[true], "ϕ"=>[0.])
output = Dict("modes"=>mode)
Processing.makemodes(output; warn_dispersion=false)[1].m  # 1
Processing.makemodes(output, :Ar, 1.5)
```

The explicit-gas overload raises `UndefVarError` reading `o` in
`Amalthea.Processing`. See `explicit-modes.log` and the
[product follow-up](BACKLOG.md#explicit-gas-mode-reconstruction).

### 2026-12-26 — Low-level examples

- **Improve** the examples runner and retain all ten inputs. The selection
  covers field-resolved plasma and envelope propagation in both mode-averaged
  and modal geometries, GNLSE, molecular Raman, mixtures, step index, the
  full modal integral and the HDF5 non-vector plasma regression.
  Each script has its own module, seeded task and temporary directory.
  Its own imports and a direct solver call must work. Removing the call,
  putting it in text, a function or a dead branch, duplicating it and
  introducing a syntax error all fail the harness controls. Check both
  display-import forms and unique entries.
- Require the shortened physical length, every saved position, spectral
  dimension, finite data, input energy and field change. Reopen the HDF5
  result. This catches missing output or an inert simulation even if
  evaluation terminates cleanly. Preserve the explicit boundary at the
  solver for these ten scripts. Interactive plots and the longer example
  settings are outside this smoke test.
- **Verified** with the examples bucket, 102 passes in 130.9 s in
  `examples-1.log` under the local 20261226 evidence directory.

### 2026-12-26 — Julia ABI and installation

- **Retain distinct interfaces, improve both** `test/test_rust_ffi.jl`
  (checkout library, interleaved pointer, zero length and partial buffer
  with two-sided signed sentinels) and `amalthea/tests/test_julia_ffi.jl`
  (automatic typed complex array conversion and all entries).
  The shared `amalthea/tests/ffi_helpers.jl` resolves the library from
  the crate and platform suffix, independently of the wrapper. It
  releases each engine in a `finally` block.
- **Improve** `amalthea/tests/test_scans_io.jl`. The former assertions
  accepted I/O error -2 throughout. Require exact null handling, both
  checkouts, success and failure marks, an HDF5 read of [2,3,0], a
  reopened queue continuing at 2, exhaustion and [2,3,2]. Isolate
  library selection, paths and lifetimes. **Verified** together with
  both ABI variants and installation policy in `ffi-1.log`, 33 passes.
- **Keep** `test_install_policy.jl`. Four published triples, four
  unsupported combinations, host call and six prebuilt settings pin
  the release and CPU-only boundaries including spacing, case, invalid
  input and required CUDA. No build or network access required.
- **Improve** `amalthea/tests/test_stepper_dispatch.jl` and
  `test_gpu_cuda.jl`. Cover resolved auto, explicit and unknown portable
  requests, null read and free, required CUDA and the optional Vulkan/CPU
  cascade. In `ffi-dispatch.log` all eight host checks on the first item
  passed. Required CUDA correctly failed with 6 (Vulkan) instead of 5 on
  the intentionally CPU-only library. Device verification is recorded
  with the CUDA gate.

### 2026-12-26 — Backend settings and fallback

- **Merge** the identical default helium propagation in
  `test_backend_config.jl` into `test_native_default_workload.jl`.
  Retain Julia opt-out in the former including without a local library.
  Both default workloads, plasma capillary and noisy GNLSE, keep
  noise enabled with a fresh RNG, check finite evolving fields at both
  saves and observe the actual stepper. `backend_controls.jl` clears
  all eleven switches, resets the observation and restores it and the
  warning flag even on errors. Test all nine boolean keys against exact
  1, 0, true and typo, and both policies for aliases, case and unknown
  strings. Whole-config comparisons catch cross-wiring. **Verified**
  with native off and legacy stepper and ionisation on in the parent,
  including installation, 97 passes in `defaults-1.log`.
- **Improve** `test_native_phase8.jl`. Retain explicit/default identity,
  endpoint and 50-save dense regression. Replace the brittle requirement
  for a nonzero rounding difference by actual dispatch observations.
  Require every column within 1e-9. The N₂ fallback is due to reversed
  Kerr THG. Raman itself now supports both flags. **Verified** in
  `phase8-1.log`, 47 passes, worst dense discrepancy 5.284e-14 or less,
  exact agreement for the fallback.
- **Improve** `test_native_density_guard.jl` (linear, isolated midpoint,
  isolated end, unknown length and accepted constant, finalized handle)
  and `test_native_ineligible_guards.jl` (unknown closure now has a
  measurable exponential solution, missing and NaN lengths, finite
  control, absent PPT handle and both gradients). Require the relevant
  rejection reason. Freshly observe all eight dispatches, grid and input.
  **Verified** in `guards-1.log`, 78 passes. Two-point He ADK and
  three-point N₂ Raman had zero fallback discrepancy with effects
  3.268e-4 and 4.281e-3 respectively at a 1e-6 trajectory bound.
- **Consolidate** the two reversed and two ordinary Kerr setups in
  `test_native_kerr_thg_guard.jl`. The tuple actually constructs a
  modal problem. Assert that geometry and both rejection causes. For
  both allowed grids compare against linear propagation, a Julia step
  and the full trajectory. **Improve** `test_native_phase0.jl` with
  exact signed complex exponentials for five adaptive steps and the
  requested and accepted endpoints, zero errors, advancement, dispatch
  and finalization. **Verified** together in `zero-kerr-1.log`, 126
  passes. Both modal effects were 0.005019 with errors below 6e-17.

### 2026-12-26 — Mode-averaged CPU reference comparisons

- **Consolidate** paired time, field and step checks in
  `test/native_comparison.jl`. Identical starts, accepted trials,
  advancing clocks, finite values and the live backend are required.
  Check the original accepted state and interpolate to the actual
  propagation distance. Derive the inactive control from exp(Lz) or
  the same setup with one response removed. Require both separations.
- **Improve** `test_native_phase1.jl`. Keep adaptive errors and step
  proposals, embedded fourth-order state, fifth-order separation, fresh
  restart, deliberate rejection and retry, four fixed steps and 21
  interpolated saves. Consolidate duplicate interpolation comparisons
  into explicit repeatability and movement between the two queries.
  The ordinary Kerr solve now has a linear control.
- **Improve** both `test_native_phase2.jl` items. Keep the envelope
  adaptive step and fixed trajectory. Separate low-field and active
  plasma. The previous PPT Julia reference could execute the same Rust
  LUT. Disable both switches for its construction, inspect handles and
  compare with Kerr alone at the same input. Preserve the historical
  missing-density regression and require a strong-field step too.
- **Verified** 166 checks in `early-1.log`. Real and envelope Kerr
  effects both exceeded 4.22e-4. Strong PPT changed the solution by
  0.0255064. Largest step discrepancy 3.35e-16 or less, largest endpoint
  discrepancy below 3.46e-15. Low-field PPT agreed with Kerr within 1e-10.

### 2026-12-26 — Reduced Marcatili loss reproducer

Both dispersion batches agree with each other on a negative imaginary
index for the reduced mode. The scalar path gives positive loss. Over
the active grid, the largest discrepancy is 8.30906e-6. The following
independent comparison uses the user-facing linear operators.

```julia
using Amalthea
g = Grid.RealGrid(0.2, 800e-9, (200e-9, 3000e-9), 1e-12)
m = Capillary.MarcatiliMode(125e-6, :He, 1.0; model=:reduced, loss=true)
fixed = first(LinearOps.make_const_linop(g, m, 800e-9))
op! = first(LinearOps.make_linop(g, m, 800e-9))
variable = similar(fixed)
op!(variable, 0.0)
i = argmin(abs.(g.ω .- PhysData.wlfreq(800e-9)))
real(fixed[i]), real(variable[i]), extrema(real.(variable[g.sidx]))
```

Results were -0.07075908906101201, -0.0 and (-0.0,-0.0), with
`AMALTHEA_USE_RUST_DISPERSION` set to either 0 or 1. For the full model
both methods give -0.07075700728700508 at the same index. See `reduced.log`
and `reduced-operator.log`. The scalar sign check for the reduced model
remains a [product follow-up](BACKLOG.md#reduced-marcatili-loss).

### 2026-12-27 — Six Julia kernel cases

The starting selection `kernels-before.log` reported 41,973 passes. The
majority were repeated scalar dispersion assertions. The following cases
retain every frequency and strengthen the setup. File names are under
`test/` and the evidence remains under `$o`.

| Item | Decision and verification |
|---|---|
| `test_dispersion_rust.jl`, Zeisberger | Merge the HE11, TE01 and TM01 loss loops, HE11 lossless and half-loss, repeated z and β checks into `dispersion_comparison.jl`. Compare scalar and disabled Julia against enabled Rust. Verify every β, phase, loss magnitude and sign, exact zero loss, cache reuse across both queries, invalidation at 0.1 m and restoration at zero. Count actual core-index evaluations. |
| Same, Marcatili | Replace self-comparison and duplicate HE11 run by the same controls. Keep HE11 full with and without loss, reduced with loss and TE01 full. Add TM01 and lossless reduced. Keep the signed batch comparison. The [reduced sign finding](#2026-12-26--reduced-marcatili-loss-reproducer) limits the scalar check to real part and loss magnitude for that one configuration. |
| Shared dispersion setup | Check that only the enabled closures own a live handle, without generated field names, and reject fallback warnings. The first attempt assumed one wrapper layer. The final traversal follows captured functions with cycle detection. `dispersion-2.log` passed 205 checks across 11 × 2,912 bins, worst batch relative error below 2.23e-16. |
| `test_ionisation_rust.jl` | Keep 512 physical knots and 200 interior samples. Separate default, explicit kernel-only, opt-out and no-handle states. Test scalar and signed vector evaluation, adjacent floats around both cutoffs, above-domain clamping without warnings, strided sentinel output and handle release. Maximum relative rate error 1.42e-14 or less. |
| `test_raman_rust.jl` | Replace the duplicated default constructor with real interface eligibility, including absent toggle, variable damping, unsupported bare oscillator and empty bank. Compare the enabled ADE against independent FFT, preserve the 3e-3 strong-point checks, cover tails, reversal, additive accumulation, density, no carry-over and release. Worst strong-point error 0.001149 or less and whole-field 8.634e-5 or less. Together with PPT, 47 passes in `legacy-responses-1.log`. |
| `test_stepper_rust.jl` | Keep weak versus maximum norm decisions and require their specific refusal. Integrate a known polynomial. Retain accepted, rejected, four fixed steps and nonlinear restarts for zero and negative linear terms. Merge duplicate interpolation calls into repeatability and stage-preservation checks. Observe seeded public capillary Julia and callback solves from fresh reports. Relative discrepancy 3.41e-19 or less. |
| `test_qdht_rust.jl` | Consolidate forward and inverse real and complex matrices, seeded inputs, explicit normalization, wrong widths with intact data, both round trips and teardown under off, auto and on. The former integration could bypass both transforms via the resident solver. Force Julia on both sides, verify each transform and compare identical inputs at the midpoint and end with a resolved beam and a separate linear solution. Effects 0.006894 and 0.01323, maximum error below 2e-15. Keep default and explicit opt-out. Together with the callback stepper, 208 passes in `legacy-steps-1.log`. |

### 2026-12-27 — Group scheduling and restart

The separate timing selections for physics, interface, multimode,
propagation, fields, examples and I/O passed 3,142, 638, 101, 85, 614,
102 and 4,934 checks respectively. See `*-timed.log`, the corresponding
`*-timed-sets/` and `io-sets/`. The timings record concurrent load.
Refreshed the five remaining non-native group headers and removed stale
estimates. The first Julia reference export completed all 20 families
(`export-2.log`, `oracles/manifest.json`). Temporary build environments
were no longer present on resumption. The new path is in `$o/path`.

### 2026-12-27 — Cold package load

**Improve startup.** The inherited kernel selection crashed twice, first
with all toggles and then with the legacy stepper alone. With a local
release library and an isolated writable depot, running
`Base.compilecache(Base.identify_package("Amalthea"))` in
`julia --startup-file=no --project` with `AMALTHEA_USE_RUST_STEPPER=1`
reached a null call at the warm-up starting in `src/Amalthea.jl:420`.
See `kernel-recheck.log` and `legacy-load.log`. The direct import
[requires a product fix](BACKLOG.md#cold-load-with-the-callback-stepper).

Both runner imports and both Python preflights now use `test/load_package.jl`.
The cold control omitted only Amalthea's compiled cache. It precompiled,
restored the flag and reported both callback pointers non-null
(`legacy-cold-control.log`). All six kernel items passed 460 checks with
every legacy selector and native enabled (`kernel-recheck-2.log`).
Scheduler and validation selections passed 17 and 11 cases
(`recheck-scheduler.log`, `recheck-validate.log`). Serial discovery
via `include_string` still matches 139 scheduler identities
(`serial-loader.tsv`). The include path is relative to the entry point.

### 2026-12-27 — Spatial fields and ionisation

- **Improve and share** `test_native_radial.jl`, `test_native_radial_env.jl`,
  `test_native_free.jl` and `test_native_free_env.jl` through `native_spatial.jl`.
  The old radial waist was inside the first sample and a tiny beam could
  look linear. Sample a 150 μm waist with 32 points over 1 mm and use a
  rectangular 16 × 14 free grid. Keep both FFT conventions, step bounds,
  final accepted fields and radial worker parity. Also compare at zmax
  against a linear control and exercise the withdrawn noise keyword on
  each correct geometry. The original revision passed 104 checks, the
  augmented revision 112 in `spatial-kerr-2.log`. Kerr changed the field
  by at least 0.0001736 and the worst endpoint error was below 7.7e-16.
- **Improve** `test_native_free_threading.jl`. Keep both larger 24 × 24
  grids, compare one and four workers including signed zeroes and repeat
  four alternating GC cycles on the real grid. Verify native averages
  against Julia and a linear solution. All 68 passed in `free-thread-1.log`,
  effect 0.0001068, maximum endpoint error 2.70e-16.
- **Improve** `test_native_deterministic.jl`. Check deterministic results
  before and after a legacy handle, override, reset, automatic threshold
  and agreement of distinct accumulation orders at 1e-12. Reject inert
  input for every run. All 54 passed in `deterministic-1.log`.
- **Improve and share** `test_native_{radial,free}_plasma.jl`. Keep the
  60 and 300 μJ PPT controls and the strong radial worker comparison.
  Separate Julia rate construction, root identity, forced GC, teardown,
  accepted step, accepted field, interpolated endpoint and missing-density
  control. Strong-field effects were 5.566e-5 radial and 9.498e-5 Cartesian.
  Endpoint errors below 4.52e-16. Free passed 60 in `plasma-free-1.log`.
- **Improve** `test_native_adk_ionisation.jl`. Require the thresholded
  ADK response, separate handle-free Julia oracle, native handle ownership,
  release and identical initial spectrum and dispersion for the Kerr
  control. The 1.6 mJ case changed the solution by 0.005165 with error
  below 3.75e-15. ADK and radial PPT passed 95 in `plasma-radial-1.log`.

### 2026-12-27 — Noise input and retirement

- **Correct** `test_noise.jl` for both grids. The two-mode refusal
  previously repeated the averaged constructor with a dummy response.
  Now reconstruct the selected transform including its projection,
  FFT, normalisation and shape. The spatial tests cover both remaining
  constructors. Fields passed 102 in `noise-check.log`.
- **Consolidate** `test_native_shotnoise.jl`, both
  `test_native_envgrid_shotnoise.jl` cases and
  `test_native_radial_shotnoise.jl` in `native_shotnoise.jl`. Keep
  independent public inputs on both grids, exact seeded addition,
  explicit radial spectra, and absent RHS buffers. Require successful
  clean and noisy steps, compare both against Julia, and prove the signal
  persists at zmax. Keep seed repeatability and test changed radial seed.
  The first selection exposed local variable capture in the helper.
  Distinct output names fixed it. All 164 passed in `shotnoise-2.log`.
  Minimum effect above 3.8e-5, worst endpoint error below 7.64e-16.

### 2026-12-27 — Modal projection, Raman and workers

Shared `test/native_modal.jl` checks the selected components, dimensions,
quadrature mode, evaluation budget and nonzero launch. The common
comparison now allows the original adaptive first step before the fixed
trajectory. Numerical evidence is under `$o`.

| Item in `test/test_native_*.jl` | Decision and fault detected |
|---|---|
| `modal` | Require initially empty HE12, orthonormal modes and transfer on both sides, comparing the weak component separately. Power fraction 2.0074e-5. |
| `modal_general_order` | HE21 and TE01 test the radial J₁ path. TM01 formerly sampled y at θ=0 where it vanishes. Retain that as a zero derivative and linear trajectory and check the active x projection. Effect 0.018343. With transfer, 137 checks passed in `modal-order-1.log`, field errors below 1.52e-15. |
| `modal_full` | Keep the four angular HE11, HE21, TE01 and TM01 cases. Reuse the full HE11 result for the radial limit on both backends. 143 passed in `modal-full-1.log`, minimum effect above 0.00687 and errors below 1.42e-15. |
| `modal_npol2` | Keep both quadratures and the equal split. Verify cos⁴ projection independently and add an unequal split. Require the single-polarisation Raman refusal specifically. |
| `modal_env` | Keep scalar radial and angular solves, vector rotation and the grid-specific rejection. Add the physical envelope response rejection. Two orthogonal HE11 modes with unequal amplitudes and π/2 phase expose an incorrect conjugate term. Together with vector RealGrid, 275 passed in `modal-polarisation-1.log`, errors below 3.05e-16. |
| `modal_raman` | Keep direct N₂ vibrational FFT versus ADE. Reuse the active result against Kerr alone. Require the FFT response to have no Rust handle. Step error 2.063e-8 or less, endpoint error below 1.028e-6, effect 0.00070019. |
| `modal_threading` | Merge fixture construction for radial and angular HE11, HE11+HE12, rotated two-polarisation, N₂ worker-local Raman and six alternating GC cycles. Check exact worker parity at both observation points with an independent Julia control and keep default and raised budgets. Together with Raman, 236 passed in `modal-workers-1.log`. |

### 2026-12-27 — Variable spatial dense output

**Investigate separately.** The added zmax probe failed on all six
tapered cases in `modal-taper-1.log`, including the zero projected TM
response. The accepted states agreed within 1.59e-7, the interpolants
differed by 0.00044 to 0.00112. The two extra stages leave the operator
at θ = 2/5. `CpuNativeSim::apply_prop` calls `ensure_linop_at`, which
returns early outside the mode-averaged pressure gradient. Ordinary
stage evaluation additionally refreshes free and modal operators.

For a CPU release build, run these two setup blocks in separate
Julia processes from the project root, each followed by the common
probe. The common preamble is `using Test, Amalthea` and
`Amalthea.set_fftw_mode(:estimate)`. Use the default backend environment.

```julia
include("test/native_modal.jl")
m = Capillary.MarcatiliMode(z -> 125e-6 - 25e-6 * z / 0.05, :Ar, 1.0; kind=:TM, n=0)
case = modal_fixture((m,); taper=true)
@test all(iszero, modal_derivative(case))
```

```julia
include("test/native_spatial.jl")
case = free_profile(1.5)
```

```julia
(; rhs, grid, linop, dt, input) = case
opts = (; min_dt=dt, max_dt=dt)
jl = RK45.PreconStepper(rhs, linop, copy(input), 0.0, dt; opts...)
ru = RK45.RustNativeStepper(rhs, linop, copy(input), 0.0, dt; flength=grid.zmax, opts...)
try
    @test RK45.step!(jl) && RK45.step!(ru)
    for θ in (0.4, 0.8, prevfloat(1.0), 1.0)
        z = θ * dt
        a = RK45.interpolate(ru, z)
        b = RK45.interpolate(jl, z)
        @show θ relative_error(a, b)
        if θ < 1
            node, query = similar(input), similar(input)
            linop(node, 0.4 * dt)
            linop(query, z)
            @show relative_error(a .* exp.((query - node) .* z), b)
        end
    end
finally
    finalize(ru._handle)
end
```

`dense-profile.jl` and `dense-profile.log` in the evidence directory
ran both in isolated modules. For taper and free space respectively,
relative error at 0.4 was 2.09e-10 and 3.19e-12. At 0.8 it reached
0.000309 and 0.000475. Substituting the query operator reduced those
errors to 4.18e-10 and 6.35e-12. One float below the endpoint the
uncorrected errors exceeded 0.00057 and 0.00087, while at the endpoint
both were below 7e-10. The substitution is diagnostic only.
[Product follow-up](BACKLOG.md#variable-spatial-operators-in-dense-output).

### 2026-12-27 — Wrapped modes, tapers and pressure gradients

- **Combine** both `test_native_modal_zv.jl` cases with the HE11 → HE12
  transfer in `native_modal.jl`. Keep both actual wrapper types, 700 nm
  walls, six-tube Vincetti geometry and lossless dispersion. Observe fresh
  public dispatch and compare dispersion with the bare core. Both
  wrappers transfer more than 2.4e-5. The Vincetti 1 mm step in
  `modal-wrapped-1.log` was rejected on both sides. Check unchanged fields,
  controller and a successful 10 μm retry with the same handles. Retain the
  original fixed trajectory. Both passed 94 in `modal-wrapped-2.log`.
- **Improve** `test_native_modal_taper.jl`. Keep HE11, HE21, TE01, TM01
  and the two-mode guide. Verify radius samples, finite length requirement,
  frozen-radius and zero-response controls, both TM projections and
  transferred power on both backends (4.081e-7). The 228 accepted-state
  checks in `modal-taper-2.log` passed. Largest step discrepancy below
  2.19e-9, accepted field below 1.59e-7 at 0.05000000000000004 m.
- **Improve** `test_native_free_zdep.jl`. Exercise actual shared density,
  variable normalisation, 16 × 14 rectangular geometry and a resolved beam.
  The constant-fill effect alone was 0.1890. At fixed dispersion and
  density, freezing only normalisation gave 4.57e-6 and removing Kerr
  gave 0.02737. All 35 passed in `free-profile-1.log`, step error below
  2.75e-11 and accepted field below 1.28e-10 at 0.010000000000000005 m.
  Both variable spatial cases keep the original accepted-state limit.
  [Interior query failure](#2026-12-27--variable-spatial-dense-output)
  is a separate finding and has no passing interpolation claim.
- **Improve** `test_native_zdep_linop.jl`, complex coefficients.
  N₂O, CH₄ and SF₆ × full and reduced retain all four positions and
  now include the end, clamping, sentinels, model and coefficient.
  The hidden-metadata operator is genuinely generic. Maximum step
  error below 6.94e-14, accepted and zmax errors below 1.24e-10,
  effects above 0.0179. The constant reduced-loss finding is separate.
- **Combine** argon in the same file and `test_native_multipoint_gradient.jl`
  through `native_gradient.jl`. Preserve all β₁ positions and add both
  clamps, pressure knots, fresh sentinels, status and density. Maximum
  relative β₁ error against 1024-bit differentiation below 2.23e-16.
  The 10 mm trial failed to advance in both cases (`gradient-1.log`).
  Explicitly verify rejection, controller and accepted 10 μm retry,
  errors below 7.01e-12. Tighten both trajectory limits from 1e-3 to
  1e-6. Maximum error below 2.77e-7 including the pure linear controls.
  Distinguish the 0.2040 interior-knot effect from the constant-fill
  differences. All three gradient and both wrapper items passed 508
  checks together in `gradient-2.log`.

### 2026-12-27 — Four gas-mixture geometries

**Consolidate** `test_native_mixture.jl`, `test_native_modal_mixture.jl`,
`test_native_radial_mixture.jl` and `test_native_free_mixture.jl` through
`native_mixture.jl`. Retain Ar + Ar at equal densities. Add unequal
Ar + Kr to identify paired species weights. Check signed and zero
fields against ε₀ E³ Σργ, reject mismatched response count and duplicate
Kerr per species with the intended error, and verify the second
contribution by removing it at fixed dispersion and normalisation.
Modal and Cartesian retain the separate native half-fill gate above
1e-3, which alone could have passed on dispersion differences.

The averaged 10 mm trials in `mixture-wave-1.log` were both rejected.
Keep the original 1e-11 controller check on rejection, add the 100 μm
retry and retain the fixed trajectory. The retry passed 92 checks in
`mixture-avg-2.log`. Averaged and modal passed 173 in `mixture-wave-2.log`,
radial and Cartesian 160 in `mixture-spatial-1.log`. The smallest isolated
species effect was 8.68e-5. All accepted fields and zmax results agreed
within 4.81e-16.

### 2026-12-27 — Raman propagation

The original `raman-baseline.log` passed 14 checks. In the interface
case `raman-probe.jl` evaluated `rhs(out, input, 0.0)` with and without
the vibrational term, then tried the two steppers at 10 mm, 1 mm,
100 μm, 1 μm, 100 nm and 10 nm (`raman-probe.log`). The relative RHS
change was 0.021307. At 10 mm both rejected the step (errors 4.51445 and
4.51453), giving a spurious exact match. The earlier interpretation of
agreement at the floating-point floor is superseded.

| File under `test/test_native_*` | Case review and outcome |
|---|---|
| `raman` | Check absence of the legacy handle, vibrational eligibility, nonzero RHS difference, rejection, 10 nm retry (error 1.272e-14) and a 1 mm step (effect 1.81e-6 and error 1.26e-9). Kerr-only control at the requested 5 cm differs by 9.018e-5. Retain the original accepted field limit. |
| `raman_nothg` | Keep instantaneous Kerr fixed and compare both Raman harmonic choices in mode-averaged, radial and modal geometries. Absorb the duplicate radial one-oscillator trial with its 2e-7 bound. Require the effect and native separation to exceed the actual solve bounds of 1e-6 or 1.5e-6, replacing 1e-8. Smallest effect 3.1875e-6, worst error below 5.97e-7. Both files passed 160 checks in `raman-harmonics-1.log`. |
| `raman_env_rotational` | Keep envelope vibration, 49 carrier rotational lines and H₂. Verify physical dephasing and detect the historical unit-density placeholder using the same amplitude at the actual gas pressure. Effects at least 0.00069, maximum envelope error below 1.50e-5, rotational error below 2.41e-7. 100 passed in `raman-molecular-1.log`. |
| `radial_raman` and `radial_env_raman` | Preserve adaptive trials and both fixed worker counts with independent FFT and Kerr controls. Keep the 49-line non-harmonic trial and add a short solve. Remove the redundant native construction and repeated active trajectories. 106 passed in `raman-radial-1.log`. Minimum effect above 0.00025 and largest error below 5.74e-7. |
| `free_raman` | Resolve the waist with a rectangular grid and check accepted step, full trajectory and both distances from the Kerr-only field without re-solving the active cases. 29 passed in `raman-free-1.log`, effect 0.001366, error below 2.56e-7. |
| `raman_sio2`, silica | Keep the noisy shock default but reseed every input, verify exact addition, check intermediate broadening and control the instantaneous term. The initial 1/2000 trial rejected in `raman-gnlse-1.log`. Check rejection, successful retry and the original trajectory. Effect 1.4434, error below 5.06e-13. |
| `raman_sio2`, sampled SDO | Require actually increasing sample counts at default, 250 as and 125 as, the sampled FFT response and independent first-step and resumed control separation. Effects above 0.00172 and 0.036 respectively, errors below 9.59e-17. Both GNLSE cases passed 149 in `raman-gnlse-2.log`. |

### 2026-12-27 — Dense output and GPU policy

The focused hardware runs here and below used the same single-threaded
Julia bucket as the other groups on the host with
`PATH=/usr/local/cuda-13.3/bin:$PATH` and
`AMALTHEA_REQUIRE_CUDA_TESTS=1` after the required CUDA release build
(`cuda-prepare.log`). The CPU runs exercise the complementary skip path.

| File and case | Review, decision and verification |
|---|---|
| `test_native_dense_order5.jl`, order-5 continuous extension | Share a fine Julia solution across the five interior queries at each of four step sizes. Preserve the seven-stage control and compare it to both higher-order interpolants. Verify endpoint identity, range errors and state preservation. Native halving ratios 60.17–63.75, finest error 1.36e-12. Quartic ratios 29.77–31.85 and finest error 3.21e-11. |
| Same file, spatial stages | Require a resolvable difference from the quartic and a purely linear field, on QDHT, two modes and a rectangular grid. Compare each query to Julia and step again to catch corruption. Smallest of the three maximum quartic discrepancies 1.35e-10. The two CPU cases passed 429 checks in `dense-cpu-1.log`. |
| Same file, GPU-resident backend | Check three propagator fractions against both the CPU and an analytic exponential to 1e-14. Compare the CUDA interpolant against an explicit seven-stage reconstruction, retain the halving test and require a measurable coarse error. Halving ratios 29.77 and 31.43, finest error 1.02e-9. |
| `test_native_gpu_dispatch.jl` | Replace repeated selector setup with `check_threshold`. Check the master flag, off/on/auto/default, realistic grids and ±1 neighbors at 16384 and 32768 Kerr samples (carrier and envelope), 8192 PPT and 8193 ADK. Retain headless CPU selections, unsupported plasma and oscillator limits. Require a live CPU handle for each forced fallback. Check bank sizes 0/1/63/64/65 and both rotational and vibrational responses with each harmonic mode. |
| `cuda_controls.jl` and `native_dense.jl` | Verify backend independently for each stepper. Scope selector changes, probe a tiny resident allocation before any CUDA geometry setup, release handles, preserve the Julia owner around foreign stage reads and fail on a nonzero return code. The later common stage reader checks the return once in the helper. |

`cuda-dispatch-1.log` exposed nonfinite CPU fields in two new checks.
The zero-threshold ADK formula is singular at zero as documented in
the original exclusion. Keep this case construction-only. The synthetic
oscillators had a macroscopic strength multiplied by the particle density.
Normalize the bank to helium's per-particle Kerr scale. The two GPU cases
above and the required path 5 in `amalthea/tests/test_gpu_cuda.jl` then
passed all 505 checks in `cuda-dispatch-2.log`.

### 2026-12-27 — CUDA mode-averaged fields

All three `test_native_cuda.jl` items share `cuda_mode_avg.jl` and
`cuda_controls.jl`. Replace the three broad exception catches with
a device-only probe. Compare every stage including the initial derivative
to independent Julia and native CPU fields. Check bitwise rollback on
every rejected trial, unchanged time, the controller and the first
successful recovery. Compare both accepted and interpolated fields.

- **Kerr.** Keep the stage scale regression, the embedded fourth-order
  step and its 21 outputs. Remove the Julia self-comparison on repeated
  interpolation by taking separate copies. Check a freshly restarted
  second step, all five steps and the two public solver types at 11
  adaptive saves. The public hook identifies the stepper type. The
  matching low-level checks identify its actual device. Kerr changes
  the field by 4.23e-4 and the embedded choice by 1.46e-10.
- **Thresholded ADK.** Use a Julia-only rate handle for the oracle and
  compare with an unchanged Kerr-only reference. The field separation
  is 0.001525 on both Julia and CUDA. Preserve the rejection and
  automatic retry budget of eight.
- **Kerr and PPT.** Preserve argon at 6 μJ and its single automatic
  retry. Its 0.01629 total effect is almost exclusively Kerr. Isolating
  plasma gives just 1.98e-15. Add helium at 1.6 mJ and require both
  methods to resolve the 0.00705 plasma contribution.
- **Fixture controls.** The first run in `cuda-mode-1.log` caught an
  accidental capture of the outer Julia transform in the new setup
  closure. Bound its variables locally and checked native and pure
  handles again after control construction. The original adaptive
  accepted-state check remains at 1e-6. At the requested Kerr distance
  the CPU fifth-order and GPU fourth-order extensions differ by 1.494e-6.
  Comparing with CPU stages reconstructed at fourth order gives 2.94e-16.
  Maximum matching-order error across these three adaptive tests
  3.79e-16. All six items including dense output passed 810 checks
  in `cuda-mode-2.log` after consolidating stage reads.

### 2026-12-27 — CUDA spatial Kerr

Kept all four test identities. Share the physical beams, transforms
and controls from `native_spatial.jl` in `cuda_spatial.jl`. The original
free carrier control only required 1e-10 for a 1e-6 trajectory bound,
and the envelope measured an entirely different launch. Use the same
resolved field on all three backends and compare with the analytic
linear field. Require the active response to clear 1e-6. Check field
shapes, forced policy, every direct stage, a restored step, final
accepted field and target distance. Step and fixed field bounds 1e-12.

| `test_native_cuda_*` | Specific decision |
|---|---|
| `radial` | Keep the nonsymmetric matrix, unequal forward and inverse scales and exact QDHT restoration. Include an asymmetric stage and independent Julia derivative. Effect 1.7361e-4. |
| `radial_env` | Apply the same checks to complex fields with a varying window and complex weights. Probe only the upper frequencies separately. Effect 1.7361e-4. |
| `free` | Retain asymmetric rectangular and joint real transforms. Require a changed derivative after replacement, unchanged results following a missing pointer and zero dimension separately and a correct restored solve. Effect 1.0681e-4. |
| `free_env` | Keep the complex high-half-only regression and both adaptive and fixed trajectories. Remove reciprocal eligibility checks already exercised by each grid's own item. Effect 1.0681e-4. |

`cuda-spatial-1.log` showed that a lazy range cannot be passed as an
FFI window and the resolved radial pulse accepted the 0.1 m trial.
Materialize the vector and quadruple the trial field. Compare the
automatic retries to 1e-6 and replay the GPU time in Julia to 1e-12.
For the free envelope, a 1.69e-14 m difference between accepted positions
changed the field by 1.33e-7. Keep overflow as a separate deliberate
case in both free items with unchanged state and exact step halving.
All 418 checks passed in `cuda-spatial-2.log`.

### 2026-12-27 — Modal CUDA quadrature

`cuda_modal.jl` uses the CPU fixture with explicit polarization,
full/radial quadrature, carrier/envelope grid and molecular line options.
Keep each test ID. Compare shape-checked diagnostic node output against
Julia and each device, interior values individually, with zero boundaries,
distinct columns and a rejected short buffer. Step again after the
diagnostic and require the CUDA batch and both byte counters to increase.
Drop elapsed-time prints from correctness checks. Force a rejected trial
and an actual successful retry on the same handles. The old envelope
retry test used a different, newly initialized pair.

- `test_native_cuda_modal.jl` and `_modal_env.jl` retain all four projection
  combinations each. Check transfer into initially empty HE12 on both
  devices and Julia, the asymmetric envelope and the upper-half-only
  spectrum. Both compare with the independent linear field. Julia node
  errors below 1.35e-15 and Kerr effects above 9.99e-4.
- `test_native_cuda_modal_raman.jl` retains scalar vibration with THG,
  full rotational projection without THG, unsupported vector and
  envelope cases and the additional non-harmonic adaptive trajectory.
  Require same-method node and stage errors below 1e-6 and compare with
  the independent FFT. Vibration and rotation FFT node errors 4.435e-5
  and 5.463e-6 against effects of 0.03116 and 0.13260. Propagated effects
  exceed 0.000132. Keep the original 1e-6 CPU-GPU bound and 1.5e-6
  Julia FFT comparison.

`cuda-modal-1.log` passed 858 checks. The added FFT node and
Kerr-only controls passed all 246 checks in `cuda-modal-2.log`.

### 2026-12-27 — CUDA spatial plasma

Keep all four `test_native_cuda_*` identities with common preparation,
setter and trajectory checks in `cuda_plasma.jl`. Verify separate Julia
and native rate handles, stage recomputation after a changed field,
the first accepted step, terminal state and target against pure Julia.
Keep both free adaptive cases and force actual rejection and recovery.
Use finite errors for retry comparisons. Deliberate overflow remains
in the [free Kerr items](#2026-12-27--cuda-spatial-kerr).

| Item | Decision and measured sensitivity |
|---|---|
| `radial_plasma` | Retain Ar PPT, a plasma-only column and the zero-response control. At 0.3 mJ the plasma effect is 5.57e-5. |
| `radial_adk` | Retain both signs and adjacent floats at threshold, zero, NaN, four column amplitudes, the switch to PPT and invalid ADK after PPT. The 3 mJ response is 3.74e-7. Tighten the field comparison to 1e-10 and add 5 mJ with a 1.97e-4 effect. |
| `free_ppt` | Keep the rectangular grid, asymmetric input, plasma-only segmentation, model exclusions and adaptive solve. At 0.3 mJ the effect is 9.50e-5. |
| `free_adk` | Check the active and subthreshold sites after inverting the complex spatial axes before the real time axis. The opposite order created a reflected copy. At 10 mJ the effect is 0.1399. |

The previous setter test could read stale stages after a failed call.
Check null handle and NaN interval independently with zero Kerr,
an alternate field and a return to the original input. Preserve the
standard launch as well as each strength control.
`cuda-plasma-1.log` caught the insensitive 3 mJ comparison. In
`cuda-plasma-2.log` the two radial tests passed 175 and 130 checks.
A stale variable name in the new free-space helper prevented the
other launches. Corrected and reran them with mode-averaged Raman,
894 passed in `cuda-last-1.log`. Free fixed errors below 1.34e-15.

### 2026-12-27 — Rust queue completion reproducer

`amalthea/src/scans.rs::mark_completed` documents rejection of
out-of-range indices and a negative status for I/O failure. The
isolated two-point probe in `queue-probe.jl` checked out index 0,
completed it with status 0 and read back [2, 0]. Completing index 2
also returned 0 and left [2, 0]. After checking out index 1 and moving
the file aside, checkout returned -2. Completion still returned 0.
The file remained absent and the saved copy contained [2, 1].
See `queue-probe.log` from Julia with the CPU release library and
resolved HDF5. Track the [product issue](BACKLOG.md#scan-queue-completion)
separately. No regression test enshrines success for either error.

### 2026-12-27 — Rust build policy and queues

`cargo-cpu-initial.log` reports 107 unit, five policy and one process
test passing plus the ignored child. Without the required flags, 18
tests returned early. Use separate required HDF5 and device results.
No doctests or PyO3 Rust unit cases were collected. The integration
target `tests/build_policy.rs` includes the build script once.
Use `src/test_directory.rs` behind the test configuration for owned
directories, atomic creation, collision handling and cleanup on unwind.

| Rust case or helper | Decision and failure distinguished |
|---|---|
| `cuda_build_mode_has_explicit_policy_and_strict_test_precedence` | Keep all policies, trim, case, invalid input and explicit off under a strict request. |
| `cpu_only_build_writes_dummy_ptx_without_nvcc` | Verify fallback content on missing compiler, including a stale destination. |
| `explicit_off_never_invokes_configured_nvcc` | Require the fake compiler to leave a marker under an active policy. A non-existent compiler could previously give the same result for both policies. |
| `compiler_success_without_output_cannot_reuse_stale_ptx` | Test both automatic and required policies against stale valid-looking output. |
| `strict_cuda_build_rejects_missing_nvcc` | Check the missing and unusable path variants. No silent CPU acceptance. |
| `real_ptx_requires_nvcc_output_markers` | Remove each marker in turn and retain a complete positive fixture. |
| `generated_raman_limits_agree_in_both_languages` | Check generated Rust and CUDA capacities against 64. |
| `test_flock_lock_new`, `test_flock_lock_new_error` | Preserve contents on a second open. Exercise locking and unlocking on both descriptors. Use an absent owned parent for the error. |
| `test_hdf5_close_errors` | Check invalid object closes and injected file-close errors through point writing, init, checkout and completion. Prove injection consumption, success controls and persisted [2, 3]. Free the queue on unwind. |
| `test_hdf5_independent_files` | Keep four simultaneous workers with eight explicit write, close, reopen and read cycles each. Distinct worker and round values expose contamination. |
| `test_hdf5_io_basic` | Keep nested f64 and complex reopen checks. Share bounded direct HDF5 memory selections with the bounds test. Explicitly check file close. |
| `test_hdf5_buffer_bounds` | Preserve initialized backing storage and sentinels. Require the right error for lengths 0, 2, 3 and 5 against 4 and intact data. Retain all three empty types. |
| `test_hdf5_dataset_extent_validation` | Keep short and long maxdims, rank 33, scalar versus vector, matrix shape, resize and reopen controls. Differentiate overflow, field size and z count before locking or replacing output. |
| `test_hdf5_queue_extent_validation` | Keep wrong rank or size, existing states, new and resumed queues, missing parent and invalid file. Check successful closes and exact next index. |
| `test_hdf5_scan_queue_flock` | Preserve in-process transitions, exhaustion before and after completion, persisted success and failure and documented null FFI behavior. |
| `test_hdf5_queue_processes`, `queue_worker` | Keep the ignored worker as a subprocess target. Four workers plus reopen and drained helpers run on fresh and resumed 64-point queues. Require the special helpers to publish completion and each normal worker to report its own first claim. Preserve exact set, status, barriers, timeout and child cleanup. |

Local `cargo test --locked --release` with `--test build_policy` and
`scans::tests` passed 7 and 2 cases (`rust-policy-1.log`,
`rust-lock-1.log`). `julia --startup-file=no --project test/run_rust_hdf5.jl`
passed all seven required unit tests and the process parent, with
12 child invocations (`rust-hdf5-1.log`). HDF5 diagnostics during
failed opens are expected. Unix host only. The Windows fake compiler
and LockFileEx paths require Windows.

### 2026-12-27 — CUDA PPT nonfinite input

`ppt-nan.jl` in the local evidence directory feeds
`ppt_ionization_rate_vector` the same LUT (fields 1, 2, 3, rates
exp(field)) and input [0, 1, -2, 3, 3.1, +Inf, -Inf, NaN] before and
after `init_simulation_engine(5)`. Checked the resolved hardware code
5. Both calls returned 0 and agreed through the first seven outputs.
For NaN the CPU returned 20.085536923187668, the documented maximum.
The GPU returned NaN (`ppt-nan.log`). The kernel's two ordered
comparisons both fail on NaN. Track [the defect](BACKLOG.md#cuda-ppt-nan)
separately. Keep finite overshoot and both infinities as active GPU
checks and retain the scalar NaN tests. Do not teach the suite that
NaN is an acceptable ionisation rate.

### 2026-12-27 — Rust numerical tests

The following decisions cover the named unit tests in `amalthea/src`.
`cargo test --locked --release --lib -- --nocapture` with the CUDA build
off passed 106 entries in `rust-numeric-1.log` after the derivative
merge and 104 in `rust-rate-1.log` after the two PPT merges.
`rust-solvers-1.log` uses one test thread. `rust-raman-1.log` records
the two revised time-domain cases. The [device run](#2026-12-27--rust-device-tests)
covers automatic dispatch. These totals include the optional HDF5
guards, covered independently by the required HDF5 gate.

| Test | Decision and discriminating check |
|---|---|
| `test_inplace_processing` | Keep ABI width and interleaving. Use raw doubles, negative gain, unequal signs, a protected tail, zero length and null. |
| `test_sellmeier_gas_derivatives` → `dispersion::tests::test_sellmeier_gas_d2n_dw2` | Consolidate the two finite-difference grids. Keep b=0.1, c=100, frequency 2, direct derivatives of the index at 1e-10 absolute, add negative frequency, zero and 6.5. Retain the original large-scale slope difference at 1e-10 relative. |
| `test_sellmeier_gas_dispersion` | Keep the separate hand evaluation of index and first two derivatives at 1, including the nonlinear square-root term. |
| `test_chebyshev_dispersion` | Keep quadratic reconstruction and both derivatives at 1e-12. Include asymmetric arguments and both domain ends. |
| `jn_matches_j0_j1` | Keep specialized order dispatch. Add independent Julia values at every point, including just below 8. Series bound 1e-13. Two-term asymptotic errors at 8, 15 and 40 peak at 3.75e-4, 1.07e-4 and 9.21e-6. |
| `jn_matches_known_values`, `jn_negative_order_and_argument` | Keep all six Julia recurrence references and both parities. Add zero argument, both signs together, large argument and rescaling down to J50(0.01) ≈ 2.92e-180. Use relative 1e-12 so zero cannot pass. Values from `SpecialFunctions.besselj`, `bessel-values.log`. |
| `test_qdht_self_inverse` | Preserve the 63-point Gaussian and imaginary zero. Check first root, monotone interior radii and direct projection to rule out identity. Require every reconstruction error below 0.004, down from 0.05 given measured 0.00333. |
| `test_integrating_factor_quadrature` | Keep the three-frequency quadratic phase. Check signed integration of degree seven with attenuation, translated origin and zero step. |
| `test_dopri5_stepper_basic` | Keep pure exponential decay. Distinct complex components, two accepted steps and seven then six derivatives detect lost FSAL reuse. Compare at 1e-11 relative. |
| `accepted_state_matches_transported_dopri_polynomial` | Keep identity, constant and variable operators and check transported final derivative. Worst 1.49e-16. |
| `nonlinear_rotation_has_fifth_order_global_accuracy` | Keep 4/8/16 accepted-step convergence, nonlinear versus linear separation and final derivative per step. Relative errors 2.81e-6, 4.60e-8, 8.79e-10. |
| `rejected_rotation_preserves_field_and_retry_is_accurate` | Require positive contraction, unchanged error history and FSAL reset on every rejection. Require motion and a valid next step on the successful retry. Error 1.84e-16. |
| `accepted_pi_factor_has_positive_previous_error_exponent` | Keep the independent PI calculation inside the unclamped region. Reversing the previous-error exponent changes the predicted ratio. |
| `nonfinite_rhs_rejects_with_finite_smaller_step` | Keep exact halving and rollback. Check underflow at a tiny step preserves state too. |
| `reproduces_a_cubic_in_the_interior` | Correct the natural-boundary explanation. Keep 50 interior samples and tighten from 1e-8 to 1e-13. |
| `passes_through_knots` | Require exact uneven knots and endpoints. Include a three-knot hand solution inside and on both exterior segments. |
| `hermite_spline_matches_julia_cspline_reference` | Keep four midpoints and two extrapolations, require exact knots, then stretch intervals independently and check the same normalized derivatives. |

### 2026-12-27 — Rust rates and Raman

| Test | Decision and discriminating check |
|---|---|
| `test_ppt_ionization_cutoff` → `test_ppt_from_samples_ffi` | Merge into the analytic exponential test. Retain 128-point closure fit, 50 MV/m cutoff, 2.5 GV/m interpolation, 6 GV/m clamp and strict rejection. Keep 64 uniform samples and 20 interior points and add 128 irregular samples, signed fields, exact endpoints, one-float cutoff, invalid inputs and each null pointer. Compare every path directly to the log-linear solution at 1e-12. |
| `ppt_far_below_e_min_is_still_zero_not_a_panic` → `ppt_below_e_min_is_zero` | Preserve 0, 0.5, 0.99, 1e-3, 1e-6 and 1e-10 and add both signs for every magnitude, adjacent float below threshold and a positive endpoint. |
| `ppt_within_range_is_positive_and_finite` | Preserve five probes. Require ordered signed values and all 32 analytic knots. |
| `ppt_clamps_above_e_max_instead_of_erroring` | Keep signed overshoots through 1e10 times the upper bound. Check the maximum independently and test its adjacent float. |
| `ppt_non_finite_inputs_never_panic`, `ppt_strict_mode_errors_cleanly_instead_of_clamping` | Keep NaN and both infinities. Check strict error reasons for nonfinite and finite high fields separately, including both signs and valid endpoints. |
| `ppt_extreme_sweep_never_panics`, `cubic_spline_lut_rejects_out_of_range_without_panicking` | Preserve both extreme sweeps of field sign. Check correct policy in every magnitude region. Keep raw LUT invalid input and require exact domain behavior even one float outside. |
| `adk_below_threshold_is_zero`, `adk_non_finite_inputs_never_panic`, `adk_extreme_sweep_never_panics` | Keep the nonfinite zeros. Check below, at and above the threshold, both signs and cycle averaging against 8 exp(−4/(3E))/E and the expected square-root multiplier. Require active values above threshold across the log sweep. |
| `test_raman_ade_solver` | Replace two zeros and a positivity check with causal zeros, the exact ramp-then-constant convolution at every active step and reuse under zero drive. |
| `test_raman_solver_ffi` | Keep null and zero oscillator handling, extend to every pointer, compare ABI, direct and analytic damped step responses. Drive first, then verify zero reset. Allow 2e-13 absolute between methods because CUDA can initialize concurrently. |
| `simd_matches_scalar_with_vector_boundaries_and_tails` | Keep oscillator counts 1–5, 49, 50 and 65 × series lengths 2, 7 and 67. Require active finite scalar data on all hosts. Poison SIMD output, check size, exact onset and every lane. AVX2 exercised locally. |
| `forcing_coefficients_match_impulse_integrals` | Preserve four frequency/damping pairs, signed and tiny coupling, independent composite quadrature and all four forcing components. Include phase 0.5 exactly. Worst relative error 1.04e-14. |
| `homogeneous_map_matches_damped_sinusoid`, `zero_step_and_zero_frequency_have_finite_limits` | Keep nonzero displacement and velocity, zero-time identity, zero-frequency limit including large damping and exact inactive drive. Worst homogeneous error 5.04e-16. |
| `affine_drive_trajectory_matches_direct_convolution` | Preserve four time regimes, four step counts, scalar replay and SIMD plus tail. Poison each reused output and require exact initial zero. Worst 2.07e-15. |
| `constant_drive_matches_undamped_closed_form` | Keep small and order-one phase and all step counts. Check every sample with the stable sine-squared form. Worst 1.26e-15. |

See [Rust numerical runs](#2026-12-27--rust-numerical-tests) for local evidence.

### 2026-12-27 — Rust device tests

`rust-cpu-2.log` and `rust-gpu-1.log` passed 104 unit entries each
with `cargo test --locked --release --lib -- --nocapture`. The second
used the host toolkit, a separate CUDA target, required build and
`AMALTHEA_REQUIRE_CUDA_TESTS=1`. All ten context-gated bodies ran.
See [required HDF5 evidence](#2026-12-27--rust-build-policy-and-queues)
for the other conditional bodies.

| Test | Decision and discriminating check |
|---|---|
| `cpu_only_build_reports_rebuild_instructions_before_driver_loading` | Keep actionable CPU error and prove the global context remains uninitialized. Verify embedded PTX markers when built for CUDA. Share `cuda::test_gpu_context` for optional and required initialization and activation of the current thread. |
| `test_cuda_native_sim_basic` | Require successful upload and step, no skips after initialization, exact controller state, original zero operator and nontrivial complex attenuation and phase at 1e-13. |
| `test_cuda_native_sim_ffi_gated_by_env_var` | Replace unsafe environment mutation with four fresh processes. Absent, 0 and true must refuse before CUDA initialization. Only 1 can allocate. Check null input, zero length, execution marker and parent environment. |
| `test_simulation_engine_dispatch` | Replace the automatic selection print with expected fallback and worker counts. Exercise all eight C codes, two unknown codes, null and direct Rust selection. Require CUDA when requested. |
| `test_gpu_qdht_numerical_equivalence` | Share direct matrix reference. Keep Gaussian and add distinct imaginary data and actual cuBLAS output reads. A host fallback alone cannot establish device coverage. |
| `tests::test_gpu_ionization_numerical_equivalence` → `ionization::tests::test_gpu_ionization_numerical_equivalence` | Move to call private GPU kernel directly. Retain 100 scalar probes at 1e-12, add signed cutoff, clamp, both infinities, strict overshoot and public dispatch. See [NaN exception](#2026-12-27--cuda-ppt-nonfinite-input). |
| `tests::test_gpu_raman_numerical_equivalence` → `raman::tests::test_gpu_raman_numerical_equivalence` | Preserve the 100-sample delayed drive and one line. Use the actual scalar solver instead of recoding the packed recurrence. Direct GPU and public result agree. Exercise 49, 50, 64 and explicit refusal with scalar fallback at 65. |
| `plasma_scan_matches_sequential_across_series_and_partial_blocks` | Retain three independent series and 513 samples. Add 255, 256 and 257, poisoned buffers, every block total including the last and every cumulative integral. NaN no longer disappears in a max reduction. |
| `adk_ionization_kernel_matches_cpu_boundaries_signs_and_cycle_average` | Keep all 12 fields and both settings. Require a nonzero peak and the actual averaging ratio to 1e-13. |
| `field_transfers_reject_invalid_ffi_arguments` | Allocate a spare element behind deliberately long probes. Check short and long field transfers and stages, null and stage 7. Require untouched output, old field, valid resync and tail preservation. |
| `free_env_c2c_plan_is_destroyed_with_the_simulation` | Use a control plan and observe the exact handle and status in Drop. A second call on a released identifier could race with reuse. |
| `mode_avg_setup_failures_preserve_the_active_cuda_configuration`, `raman_fft_setup_failures_preserve_the_active_cuda_configuration` | Keep allocation, copy and second-plan failures for each. Use one-shot thread-local injection, require consumption and recompute derivatives at two amplitudes after each failure. Original zero prefactors hid lost configuration. A successful replacement now doubles each response. |

### 2026-12-27 — Rust batch FFI

`rust-ffi-1.log` passed all eight matches of
`cargo test --locked --release --lib ffi -- --nocapture --skip cuda`
in the isolated CPU target. The substring includes unrelated coefficient
and affine cases. All three names below ran. `zeis-reference.jl` and
`zeis-reference.log` retain the independent Julia reference calculation.

| Case in `amalthea/src/lib.rs` | Decision |
|---|---|
| `test_zeisberger_neff_ffi` | Consolidate into a table. Use the first J1 root for TE and TM, retain synthetic EH and separately compare HE/EH for a common root. Distinguish the real parts by more than 1e-13. Check scalar Julia real and loss values within 1e-13 absolute and 1e-12 relative. Require exact half and zero loss where applicable. Check all complex batch entries against direct Rust within 1e-13 real and 1e-20 imaginary, invalid outputs, null handle and teardown. |
| `test_marcatili_neff_ffi` | Remove unused constants, duplicated loss-off evaluation and self-comparison. Require positive real parts, active imaginary values and residual below 1e-15 in the independent squared-index or reduced relation. Both models retain exact suppression and real-part equality. Check invalid initialization, output and handle. This covers a supplied term. See the [separate loss-sign finding](BACKLOG.md#reduced-marcatili-loss). |
| `test_qdht_ffi` | Keep all real/complex forward/inverse calls. Share a hand-indexed nonsymmetric matrix oracle with unequal gains and separate imaginary data. Check 16, 65, 16, 3 samples on one handle in modes 0, 1, 2 and deterministic 2 at 1e-14 absolute. Check bad pointers, dimensions and modes, untouched buffers and extra column. Selection alone cannot establish BLAS use. |

### 2026-12-27 — Rust Fourier transforms

`rust-transforms-1.log` passed both portable tests. All eight FFTW tests
passed with the Julia library and with the system fallback
(`rust-fftw-jll-2.log`, `rust-fftw-system-2.log`). Used
`cargo test --locked --release --lib` with `transforms::tests` or
`fftw::tests` and `-- --nocapture`. The [explicit library command](native-port/TESTING.md#5-commands)
with a nonexistent file deliberately failed all eight with load
diagnostics in `rust-fftw-missing.log`. Automatic system discovery
remains optional and names the skipped body.

| Test | Decision |
|---|---|
| `portable_direct_dft_and_input_preservation` | Keep lengths 1, 2, 3, 7, 8, 15, 16, 31, 32, 63, three calls each, 1e-13 relative DFT and inverse normalization, immutable inputs and stable scratch addresses. Check both portable wrappers, exact endpoint zeros, altered imaginary DC/Nyquist, lengths before zip and poison on each use. |
| `shared_portable_plan_distinct_worker_scratch` | Replace implicit pool with a two-worker broadcast. Require both indices, eight varying complex inputs on each worker, five rounds and exact serial results with fresh poison and reused worker-local scratch. |
| `c2c_roundtrip`, `r2c_roundtrip` | Add 15 and 31 to 16 and 32 respectively. Check all forward bins with direct DFT, input preservation, real packing and 1e-13 normalized inverse. A swapped sign pair can round-trip. |
| `r2c_3d_matches_julia_reference`, `c2c_3d_matches_julia_reference` | Share the Julia 4 × 3 × 2 reference. Check all 18 and 24 bins, including the previously unchecked complex negative-frequency component and zeros. Inverse and forward within 1e-13 absolute. |
| `split_c2c_matches_aos_c2c`, `split_r2c_matches_aos_r2c` | Keep both directions and require actual bit patterns and finite output. Remove extra spectrum copies. |
| `r2c_3d_threaded_matches_single_threaded`, `c2c_3d_threaded_matches_single_threaded` | Retain large 2048 × 64 × 64 plans. Check every finite output bit, including signed zeros, and 1e-13 normalized round trips. Replace elapsed-time loops with test-only thread-local readings under the lock and verify restoration. Both constructors reported one and four on Julia FFTW. System library lacked the thread controls. |

### 2026-12-27 — CUDA Raman propagation

Kept the four Julia items. Shared geometry, dispatch, projection,
response and retry setup in `test/cuda_{controls,raman,spatial_raman}.jl`.
`cuda-raman-complete.log` passed 1,226 assertions under the required
GPU setting, using the [focused command](#2026-12-26--julia-baseline-and-focused-command-convention).
Earlier `cuda-spatial-raman-2.log` and `cuda-sum-1.log` ended before
a summary and do not count as passes.

| Item in `test/` | Decision and discrimination |
|---|---|
| `test_native_cuda_raman.jl` | Require explicit device policy and effective CPU controls. Keep carrier vibration with and without THG, 49-line rotation, 50-line combined, envelope vibration, sampled silica and envelope auto threshold. Check six accepted states, all seven first stages, the interpolated target, actual Raman effect and adaptive retries for combined and silica. Worst carrier FFT/ADE discrepancy 1.23e-6 against 1.5e-6, rotation 2.01e-7 against 1e-6 and envelope 1.25e-5 against 2e-5 with a 6.9e-4 effect. Reduced silica amplitude retains a 2.65e-7 effect with 1.19e-16 error. |
| `test_native_cuda_radial_raman.jl` | Keep 1/49 lines × both THG settings. Check real radial active-column placement and shift, initial stage, fixed accepted step, full vibrational trajectory, independent Kerr-only control and no-THG rejection followed by acceptance. |
| `test_native_cuda_radial_env_raman.jl` | Keep envelope vibration and rotation. Verify distinct active QDHT columns and translation. Original rejection check remains 1e-10. A new accepted retry failed in `cuda-spatial-raman-1.log` at 2.58e-9 relative in the embedded error. Use 1e-8 only for this estimate, 1e-9 for retry field and require a replay at the same distance within 1e-12. Replay error was 9.24e-17. |
| `test_native_cuda_free_raman.jl` | Keep asymmetric geometry and input perturbation, 1/49/50 lines × both THG settings, vibration trajectories, no-THG rejection and retry. Exclude mismatched envelope and mixed plasma. Confirm the line sum against both partial responses with Kerr counted once. The worst sum discrepancy across geometries was 1.43e-15 at a limit of 1e-9, with either omission changing the field derivative by at least 0.023. |

All spatial vibrational target errors were below 5.74e-7 against
1e-6. For spatial rotation and combined lines retain the CPU stage and
compare an accepted device step to Julia FFT and to the response-off
control. In a CUDA process the resident CPU oscillator solver can itself
dispatch to the GPU per column. The extra full rotational path tried
during the audit was slow and shared the implementation under test.

### 2026-12-27 — Portable nonlinear and owned resident tests

`cargo test --locked --release --lib` filtered with `portable_` and
`resident::tests`, both with `-- --nocapture`, passed six (including
the two transform cases) and four respectively. See `rust-portable-1.log`
and `rust-resident-1.log` in the isolated CPU evidence.

| Test | Decision |
|---|---|
| `portable_real_mode_average_resolves_kerr_harmonics` | Keep analytic cubic fundamental and third harmonic, also assert the observed third harmonic exceeds 0.1. Verify changing the sign and halving the field scales both by −1/8. Absolute and relative limits 1e-13. |
| `portable_hilbert_has_correct_intensity_and_reuses_inputs` | The initial check assumed discarded Nyquist. [Corrected after comparison with Julia](#2026-12-28--portable-hilbert-recheck). |
| `portable_modal_worker_scratch_is_independent` | Keep fixed nodes, two polarizations and both grid types. Check 17 points in five rotating orders, one versus four scratch slots and actual pool size. Require exact serial output and a separate measurable real Raman contribution. |
| `portable_real_raman_matches_direct_causal_sum_and_resets_tail` | Use direct DFT for input and the causal-sum oracle at four phases. Require active DC, 1e-13 relative agreement and zero output and padded work buffer after no drive. |
| `owned_plasma_survives_facade_moves_and_destruction` | Keep ADK and PPT ownership through moves and destruction of neighbours. Require the pointer to equal the actual boxed owner, a stage change above 1e-3 from Kerr, stable reinitialization, exact accepted time and returned field, and identity filtering within 1e-13. |
| `normalized_ppt_segments_preserve_nonuniform_samples_and_clamping` | Keep knots, use independent Hermite basis at three interior points per interval and both signs at 1e-13, exact lower and upper clamping including adjacent floats. |
| `invalid_owned_plasma_is_rejected_before_engine_setup` | Require distinct errors for invalid plasma parameters, all seven ADK coefficients, malformed PPT lengths, order, nonfinite data, over- and underflow. Check a valid baseline, zero density and both ionized fraction boundaries. |
| `resident_windows_and_rejected_controls_preserve_field_contract` | Add direct DFT reference for unequal frequency and time windows in both grid layouts at 1e-13. Invalid step controls, field length and dense interval must leave the field and output intact. |

### 2026-12-28 — Native CPU ABI guards

This checkpoint and the preceding four sections span midnight UTC.
The focused CUDA rerun and Rust transform and resident checks finished
on December 28 UTC (still December 27 in Santiago). See the respective
logs for the individual runs. In `amalthea/src/native.rs` the `Sim`
fixture now owns and drops each handle including on failure. Replaced
the test-only plan descriptor and duplicated selection branch with
real portable transforms. Tests and production now use one plan check.

| Case in `native::tests` | Decision |
|---|---|
| `field_roundtrip_is_bit_exact` | Check both set and resync, negative zero and smallest subnormal, mutate source after copy and preserve output tail. Compare actual bits. |
| `rejects_length_mismatch` → `field_lifecycle_rejects_length_mismatch_and_bad_index` | Merge the 4-bin, 5-entry set refusal. Exercise 0/3/5 lengths for all transfers, stage families, operator and propagation, both sides of the 6/7 and 1/2 index boundaries and null outputs at matching length. Replace unbacked 100/999 lengths with allocated buffers. Check unchanged sentinels, original field and valid calls. |
| `free_native_sim_null_is_a_no_op` → `init_native_sim_rejects_null_linop_and_zero_n` | Keep null free in the constructor lifecycle test beside null operator, zero length and successful allocation and release. |
| `null_sim_rejected_by_every_lifecycle_and_setter_entry_point` | Keep original matrix. Add both dense functions, both modal diagnostics, QDHT mode and sampled Raman. Separate output pointers and verify untouched caller data. Use live plasma rates. Step is exercised separately. |
| `fftw_plans_rejects_unloadable_library_path` | Replace assumed missing absolute path with a child of a regular file. Require −2 for load failure, −1 for null, 1 for unavailable wisdom. |
| `mode_avg_params_accepts_null_optional_arrays_as_defaults` | Check the actual zero derivative and then active real and envelope DC response at 1e-13, including 3/4 envelope averaging. |
| `mode_avg_params_rejects_missing_plans` | Original 8-sample envelope failed shape validation on four bins before inspecting plans. Require correct 4/8 dimensions and change only the presence of plans. |
| `mode_avg_params_rejects_bad_dimensions_and_half_pre_pair` | Both grid types, zero and mismatched shapes including equal real bin counts but wrong length, both half-pairs and successful retry. |
| `mode_avg_params_rejects_nonfinite_active_coefficients` | Both endpoints, all three coefficient arrays, active versus masked, NaN and signed infinities, zero beta versus valid zero prefactors, invalid scalar scales and zero Kerr control. |
| `native_step_rejects_null_outputs_and_contains_panics` | Keep null handle, field and result, one forced panic, unchanged outputs and successful subsequent call with exact state. Expected panic text appears on stderr. |
| `mode_avg_noise_rejects_null_and_length_mismatch`, `radial_noise_rejects_null_and_length_mismatch` | Share a shape-aware matrix for real and complex setters on matching plans. Use full-size 8 and 16 for null tests, both complex halves, zero, 3, short, long and exact acceptance. |
| `zdep_mode_avg_rejects_wrong_call_order_and_short_gradient` | Check ordering, 0/1 gradient lengths, all nine missing pointers, then a monotone density fixture with exact vacuum group delay and square-root pressure within 1e-14 at interior and clamped boundaries. |
| `plasma_params_rejects_zero_length_before_touching_the_handle_pointer`, `plasma_params_reject_null_handles_after_mode_avg_setup` → `plasma_params_require_configured_grid_and_nonnull_handles` | Merge both pre/post null checks for each rate. The original null guard masked the zero-length case. Require −2 before setup and success after with actual PPT and ADK owners outliving the simulation. |
| `raman_params_rejects_wrong_call_order`, `raman_params_rejects_null_oscillator_arrays` | Keep distinct precondition and array errors, extend ordering to both FFT entry points, require each of the three pointers and then success. |
| `raman_fft_params_rejects_null_arrays_zero_count_and_wrong_n_time` | Keep absent transform, zero count and time mismatch. Vary all four pointers, then install a valid response on portable plans. |
| `raman_samples_require_finite_envelope_input_and_single_setup` | Split sampled cases out of the FFT test. Previously the carrier guard masked length and time validation. Require carrier incompatibility plus null, length, timestep, density, nonfinite tail, successful envelope install and repeated setup refusal. |
| `radial_params_rejects_zero_or_non_dividing_n_r` | Preserve both invalid counts and three missing pointers. Require a valid identity matrix setup, deterministic selection and all QDHT codes with out-of-range controls. |
| `modal_params_rejects_zero_or_invalid_npol_and_non_dividing_n_modes` | Preserve dimension cases, include zero polarizations and test all nine pointer omissions. Valid scalar and vector shapes must reach the distinct missing-cubature error. |
| `free_params_rejects_zero_transverse_dims_and_non_dividing_size` | Keep both zero dimensions, indivisible product and both missing arrays. Check a matched configuration reaches the missing-FFTW error. |
| `modal_zdep_rejects_wrong_call_order`, `free_zdep_rejects_wrong_call_order` | Keep distinct −3 guards. Use monotone dummy data and owned cleanup. Positive projection and variable-operator cases remain in Julia. |

`rust-native-1.log` recorded one failed **new expectation**. The
envelope DC was 3, as required by the [Kerr equation](native-port/MATH.md),
while the new test used the carrier value 4. Correcting the reference
gave 23/23 in `rust-native-2.log` with
`cargo test --locked --release --lib native::tests:: -- --nocapture --skip cuda`.
`rust-cpu-3.log` passed 103 unit entries, 7 policy and one queue parent
entry with the FFTW override. Optional device and HDF5 bodies require
their separate gates. One ignored child, no Rust doctests.
`amalthea-after-list.log` lists 112 identities overall versus 114 before.
`python-native-after-list.log` and `python-native-after.log` confirm
the extension crate still has zero Rust tests. Its installed API is
exercised by pytest.

### 2026-12-28 — Raman Hilbert edge bins

**Correct the earlier portable Hilbert decision.** The CPU comment
predates [the analytic-signal fix](native-port/PLANS.md#93-correct-analytic-signal-and-real-oversampling-edge-bins).
Do not require a dropped Nyquist bin. `src/Maths.jl` and the CUDA
mask retain the even Nyquist and double the final positive odd bin.
The Rust CPU loop drops both. This is a [product follow-up](BACKLOG.md#rust-cpu-raman-hilbert-edge-bins).
Keep the analytic DC, changing phases, high interior frequency and
reuse checks, with the known discrepant bins exercised independently.

To reproduce, take N in {8, 9} and k in {3, 4}. Evaluate
`cos(2πkj/N)` for j = 0 … N−1. Compare the output of
`hilbert_intensity` using a portable plan and normalization 1/N with
half the squared modulus from direct and planned Julia Hilbert.
The expected intensity is 0.5 at every sample. The Rust test in
`nyquist.rs` was appended only in the isolated `edge-probe` crate and run
with `cargo test --locked --release --lib analytic_edges -- --nocapture`.
`nyquist-rust.log` reports 0.5 maximum error for k = 4 in both lengths
and less than 8e-16 for k = 3. Its diagnostic pass checks the control.
`julia --startup-file=no --project "$o/nyquist.jl"` checked all eight
references with maximum error 1.34e-15 in `nyquist-julia.log`. The CUDA
mask was inspected in `raman_hilbert_filter_kernel`, without claiming
a device execution of these two edge inputs.

### 2026-12-28 — Standalone installed fixtures and solvers

The original installed checkout passed all 974 identities in 2197.50 s
(`standalone-baseline.xml`). The focused command in the following
standalone sections is `python3 "$o/focused_standalone.py" "$o/oracles-final" "$d/review/bin/python" "$o/<log>.xml" python-native/tests/test_<module>.py ...`.
The driver uses a fresh working directory outside the source tree,
`-I -X utf8 -m pytest -q -s`, the CPU environment, available completed
reference families with matching source hashes and a zero-skip XML check.
Here `$d` is the isolated directory in `$o/wheel-path`. The local
checkout wheel is under `prebuild-wheels-27/checkout/`. Development
runs during export are followed by a full verified export and both
distribution checks.

| Test or shared setup | Decision and discrimination |
|---|---|
| `python-native/tests/_checks.py`, `conftest.py` | Consolidate the relative norms and fixture paths. Enforce exact nonempty shapes, finite operands and scaled norms, including a distinct zero reference path. Keep immutable exports and a consumer-local PPT session cache separate from mutation scratch. All 974 collection identities matched after extraction. The sdist includes the helpers. |
| `test_foundation.py`, portable transforms and validation | Keep eight lengths across trivial, odd, prime and power of two. Check the list actually passed across the binding, repeated forwards and inverses on changed data, invalid inputs followed by reuse. Compare odd and even Hilbert, DC, highest positive, Nyquist and padded convolution with explicit Fourier conventions. |
| Same, grid axes, invalid grid, taper, import and Julia grid | Retain both classes, every bad keyword and edge. Check units, ordering, axes, support and window values. Isolate import to detect a Julia dependency. Require the five named setups in `export_grid_oracle.jl` and their arrays and masks. |
| `test_solver.py`, nonlinear adaptive, dense order, restart, filter cadence | Check both solution orders, analytic fields, rejected trials, dispatch, saved positions and independent linear control. Keep convergence ratios, split solve, filter cadence and subsequent field synchronization as independent failure modes. |
| Same, callback errors, invalid outputs, limits, filter exception | Check exception object, first failure, lifetime, shapes, finiteness and invalid control types. Move the repeated filter exception from four fixture-dependent boundary cases to one independent test and include input mutation. |
| Same, independent Julia solver, initial step and filtered boundaries | Retain the exported fixed, single interval and adaptive paths for both orders in `export_solver_oracle.jl`. Require both out-of-range initial steps, later bounds and filter behavior exactly at saved boundaries. |
| `test_variable_solver.py`, variable solver and effects | Keep all seven variants × two orders in `export_variable_solver_oracle.jl`. Validate the one fifth-order filtered adaptive repetition failure on both sides. Require call order, steps, rejection and full fields for the other thirteen. Variable, nonlinear and filter controls distinguish omitted terms. |
| Same, constant callable, exceptions, invalid results, teardown, refinement | Retain constant equivalence and owned outputs for both orders. Require the original error and immediate stop at initial, stage and dense calls. Check invalid shape and value, collectability and first-order convergence for the frozen endpoint approximation. |

`standalone-guards.log` rejects broadcasting, empty comparisons,
a nonzero against zero and nonfinites on either side. Scale controls
include 1e-260, 1e270 and complex fields. With the grid variable absent,
only the grid check skipped and the independent filter case ran.
A supplied missing path deliberately failed (`standalone-guards-env.log`).
See `helper-sdist.log` and `standalone-shared-list.log` for packaging
and collection. `native-foundation-1.log` passed 30 with grid error
≤1.12e-16. `native-solvers-1.log` passed 48. Fourth and fifth analytic
errors were 6.79e-10 and 3.33e-12 against 1e-8 and 1e-10. Fixed-operator
Julia errors were ≤4.84e-16 including windowed runs. The variable
adaptive runs accepted 20 and rejected two, with error ≤2.07e-12.

### 2026-12-28 — Complex data pulse order

[The input design](native-port/PYTHON_NATIVE_PLAN.md#rich-pulse-inputs-and-custom-input-propagators-2026-09-09)
explicitly supersedes its original frequency-order approach in the
source-order refinement. Julia DataField and `DataPulse` both unwrap
before sorting.
In `"$d/review/bin/python" -I "$o/complex-order.py"`, use frequencies
[1.8, 2.1, 2.3, 2.7, 3.0] × 1e15, powers [0.01, 0.3, 1, 0.4, 0.01],
phases [0.2, 2.2, 4.2, 6.2, 8.2] and zero-based order [2, 0, 4, 1, 3].
At 1 pJ on the 800 nm, 500–1800 nm, 600 fs grid, sorted complex inputs
match the explicit phase to 1.17e-15 and shuffled explicit inputs are
identical. Shuffled complex inputs differ by 1.1710375 on EnvGrid and
1.1710723 on RealGrid (`complex-order.log`). This is expected. The
permuted samples have principal arguments less than π apart. Their
phase after sorting differs by −2π on the last three samples.
`julia --startup-file=no --project "$o/complex-order.jl"` checked the
two phase references directly against `Fields.DataField` to 8.89e-16
(`complex-order-julia.log`). Withdraw the initial defect classification
and test the distinct input contracts on both grids.

### 2026-12-28 — Molecular, pulse and result tests

| Standalone case | Decision and discrimination |
|---|---|
| `test_molecular.py`, independent setup | Keep the 27 gas variants from `export_molecular_raman_oracle.jl`. Assert gas, active terms, temperature, J bounds, parameter keys and densities (0, 0.1, 1 and 20 amagat). Require a zero response and exact empty arrays for N2O vibration, CH4 and SF6 rotation and disabled O2. All others need active oscillators and signal. For H2, D2 and CH4 with vibration, verify the singular zero-density Julia sample and Python exception. |
| Same, constants and rejections, effects, high precision, ownership, invalid axes, options, density and material | Retain six constants and require specific O2 and truncated H2 failures even if the exporter accidentally drops a case. Keep density, temperature and branch effects plus a 100-digit rotor calculation. Require returned copies to withstand deliberate mutations and distinguish fresh densities. Verify empty keys before testing lengths. Preserve six invalid axes, seven options, invalid gases and density shapes and values. |
| `test_pulses.py`, Julia pulse inputs, effects | Keep seven inputs per backend from `export_pulse_oracle.jl`. The native RHS check used Python twice. Invoke the native binding, check requested and actual backend, transform, fixed interval and full save axes. Move both common omitted-term controls to one case. |
| Same, coherent sum, aliases, gain, interpolation, callback, validation and unordered data | Retain factor-four energy, post-normalization gain, serializable callback names and cubic refinement. Specify zero absolute tolerance at 20 pJ. Check independent retained fields, original errors and return to the original spectrum after failures. Distinguish invalid collections. Preserve zero-edge and nonoverlap paths, add both grids and [explicit winding controls](#2026-12-28--complex-data-pulse-order). |
| `test_real_pulses.py`, independent Julia, analytic signal, real arrays, callbacks | Keep all eight setups from `export_real_pulse_oracle.jl`, including the CEP peak power control versus real-signal squaring. Check every error individually to reject NaN. Drive the highest odd bin beside DC and even Nyquist. Retain both domains, real projection, renormalization and no mutation. Require actual half-gain fields on each reuse and distinct failure reasons. |
| `test_output.py`, roundtrip | Parameterize each format independently for GNLSE, carrier and modal response. Compare keys, dtypes, complete JSON and arrays to a common snapshot before writes. Check gzip and no pickle, independent FFT reconstruction, detached reads and replacement with changed metadata. A missing optional extra can no longer suppress NPZ coverage. |
| Same, invalid metadata and optional dependency | Retain both formats × four nested invalid values. Require specific JSON exception types and unchanged bytes. Bound and isolate the no-h5py process, read back NPZ and check the original transitive dependency error separately from the installation hint. |

The [installed commands](#2026-12-28--standalone-installed-fixtures-and-solvers)
produced `native-helpers-1.log` (472 passed, four intentional empty
tables rejected by the stricter norm). `native-molecular-1.log` then
passed 45 with worst oscillator/response error 2.78e-15 and rotor error
2.60e-15. `native-pulses-1.log` passed 23. Envelope setup error ≤8.47e-15,
interval ≤5.64e-15, full ≤5.91e-15. Omitting a pulse or gain changes the
field by 0.895 or 0.304. Interpolation error fell from 2.81e-4 to 8.36e-7.
`native-output-1.log` passed 15 with exact reconstruction for all six
format and model pairs.

### 2026-12-28 — Julia Rust scheduling pass

Ran the local strict GPU group with `AMALTHEA_REQUIRE_CUDA_TESTS=1`,
`AMALTHEA_TEST_REPORT_DIR="$PWD/$o/rust-timed-sets"` and
`python3 test/parallel_group_tests.py --group rust --max-workers 3 --update-timings-only --log-dir "$o/rust-timed"`.
All 86 items passed with 529 nested test sets, 8,713 direct passing
assertions, zero broken and zero skips. Kept the fresh one-item
measurements in `test/rust_test_timings.txt` for scheduling only.
See `rust-timed.log` and the individual reports.

### 2026-12-28 — Scalar and resident solvers

| Standalone case | Decision and discrimination |
|---|---|
| `_checks.py`, `_resident.py` | Replace six duplicate two-block readers with one finite, even-column check. Use fresh GNLSE inputs instead of importing another test module. Check requested and actual backend, stepper, evaluator, FFT, field axes, saves and accepted endpoints together. Share the private solve call, recovery and validation controls. Keep carrier and envelope setups and equations independent. |
| `test_gnlse.py`, Julia GNLSE and sensitivity | Keep 12 setups × two evaluators in `export_gnlse_oracle.jl`. Require the requested path for setup, fixed, adaptive, public and interval solves. Retain the base SDO waveform here. Consolidate repeated silica waveform comparisons in `test_julia_normalization_and_untapered_response` for all three resolutions. Keep omitted Kerr, Raman, shock and loss signals. |
| Same, energy, aliases, arrays, analytic loss, invalid configuration, invalid arrays, Kerr | Keep both array domains, caller ownership and pulse provenance. Check picojoule energy with no absolute floor, whole-field reconstruction and specific invalid input diagnostics. Derive active-bin amplitude independently as 10^(−1.5 z/20) from power dB/m. Keep 12 invalid configurations and instantaneous phase for both backends × three delayed fractions with a wrong-fraction control. |
| `test_raman.py`, normalization refinement, Julia coefficients and response, sensitivity | Keep three quadrature resolutions, the 1 ns tail estimate, refined Julia normalization, default discrepancy prediction, endpoint and two contrasting response models. Reject negative error estimates. The exporter deliberately refines setup and fixed/adaptive solves while the public trajectory uses Julia defaults. |
| Same, causal convolution and ownership, unused widths, zero scaling, metadata | Retain direct convolution including a last-sample impulse and exact causal zeros. Construct repeated models with the **same** resolution in both cases and compare waveforms before mutation. Require a nonempty reference before zero scaling. Check inert SDO widths, gamma off and saved model identity. |
| `test_resident.py`, initial step, backend selection | Preserve both orders and bounds directions. Require the small initial step, one rejection for the large step, and all later spacings. For explicit and automatic dispatch retain Python stage and filter traps, repeated solves and a separate callback reference. |
| Same and `test_real_resident.py`, lifecycle, adaptive rejection and restart | Keep four fixed cases per family, matching endpoints, window-off control and active window effect. Check accepted and rejected counts, monotone endpoints through overshoot and a mid-run restart. Pass the selected fourth or fifth order into both failure controls, which previously repeated the fifth-order check. |
| Both, analytic dense convergence and private configuration | Retain the complex phase integral and the real cubic solution at interior, near-endpoint and endpoint positions. Require decreasing nonzero errors, a final accuracy bound, convergence ratios and sensitivity to nonlinearity. Keep shape and scale rejections, including odd carrier lengths. Isolate Raman time and sample errors, invalid positions and solver controls. Require an active Raman control and deterministic recovery with the original configuration. |

[Focused command](#2026-12-28--standalone-installed-fixtures-and-solvers)
for `resident real_resident raman gnlse pulses` passed 84/84 in
`native-resident-2.log`. GNLSE fixed error peaked at 9.36e-14 against
1e-13 for nonzero frame terms. Adaptive and entrypoint errors were
≤3.55e-13 against 1e-6. Minimum omitted-term effect 0.003157. Kerr
errors ≤4.38e-16 at one step and ≤2.02e-14 at the last save. Silica
quadrature differed by 1.34e-15. Each resident adaptive run rejected
once and agreed within 6.58e-16. Finest analytic errors were
1.21e-8 and 2.84e-10 for the envelope, 1.47e-9 and 1.63e-11 for
the carrier, in fourth and fifth order respectively.

### 2026-12-28 — Standalone materials and modes

| Case | Decision and discrimination |
|---|---|
| `test_materials.py`, Julia material setup | Require exactly the 16 exported gases, 15 temperature and pressure pairs and seven wavelengths in `export_material_oracle.jl`. Keep version and physical constant checks. Check each sample at 1e-13 and each inverse at 1e-10. Require owned arrays, positive density or exact vacuum, and every finite gamma including the separate missing-Air error. |
| Same, broadcast, sensitivity, validation and reference refractivity | Keep the 3 × 2 broadcast grid, thermodynamic response to each input, optical pressure change, alias equality and HeB difference. Mutate returned vacuum data and check both the original axis and a repeat. Keep all zero pressures and invalid inputs and the three independently tabulated 800 nm refractivities with zero imaginary part. |
| `test_modes.py`, silica, other cores and cutoff | Keep complete packaged table equality, optical interpolation including absorption and three constants. Check both loss states and row counts for He, N2, vacuum and the absorbing cutoff. Require the imaginary part to be strictly positive only for active cutoff loss. |
| Same, Julia mode setup | Keep `export_mode_oracle.jl`'s five mode identities × two models × loss × profile. Previously normalization and area errors were overwritten at each position. Assert all three explicitly. Require ten optical and twenty field rows at each, exact off loss and positive on loss. Check both zeroth and first dispersion and all seven common-sample estimates with validated frequency scales and nodes. |
| Same, derivative sample and high precision | Keep seven exact stencils, three shifted bound estimates and independent 100-digit exponential refinement. Assert both coordinate sets and function values to stop a mispaired fixture passing. Retain the truncation and evaluation roundoff bound for float64. |
| Same, spatial integral, callbacks and validation | Keep independent Bessel-field power and fourth-moment integrals for four modes. Isolate pressure and radius, check cladding mutation against an unmutated constant, preserve call count and array ownership. Compare vacuum group delay with zero absolute tolerance and reject a missing waveguide term. Distinguish keyword types from invalid values, vector derivatives, nonfinite values and propagated exceptions. |

[Focused command](#2026-12-28--standalone-installed-fixtures-and-solvers)
`materials modes` passed 83/83 in `native-materials-1.log`. Maximum
relative gas error 8.49e-16 and mode setup error 1.78e-15. Radius-only and
pressure-only changes gave 1.78e-6 and 1.27e-4. Seventh derivative
float64 error 1.684e-6 against a 6.396e-5 bound, refined error 1.82e-18.

### 2026-12-28 — Constant capillary, Raman and plasma tests

| Case | Decision and discrimination |
|---|---|
| `_capillary.py`, shared constant model | Replace four duplicated setup, interval and full-trajectory sequences. Require 90 case/backend combinations from the capillary, real capillary, plasma and Raman capillary Julia exporters. Read expected response types and entrypoints from the case identities, plus each saved axis. Check selected order and grid, zero masked bins, signed loss and phase residual on the raw β scale. Recover β₁ from opposite band edges and β₀ for envelopes when raw β is exported. Both short solves now use the short model. Keep identical operators for single intervals and independent construction for full solves. |
| `test_capillary.py`, Julia capillary and effects | Keep seven envelope cases × two backends. Check energy, area, density, raw β, native versus Python RHS and each field. Omitted Kerr, omitted loss, HE12 and molecular Kerr all affect the reference above 1e-5. |
| Same, aliases, pulses, output, explicit rejections and profiles | Keep native stage and filter traps, rich and array inputs and gas provenance. Check automatic versus explicit execution, all 11 rejected combinations, original profile exception versus immediate unsupported backend, and inferred nitrogen Raman against both explicit on and off. |
| `test_real_capillary.py`, Julia capillary and effects | Retain eight carrier cases, 15 paths including Python-only Kerr without THG. Keep both orders, finer sampling and sensitivity to mode, loss, Kerr and THG. |
| Same, native output, inputs and THG selection | Keep the alias and stage traps, both array domains, real FFT axis lengths, rich and saved fields. Verify actual linear output with THG off and a Kerr control. Rename `test_real_capillary_thg_selection_and_plasma_default` to `test_real_capillary_thg_selection` since its inputs force plasma off. Test omitted plasma in the selection case below. |
| `test_raman_capillary.py`, Julia, effects, callback avoidance | Retain all 24 names and 46 backend cases, five public entrypoints, six gases, component switches, temperature, plasma, THG and fourth order. Require the expected Raman array even when a missing response would previously bypass comparison. Retain ten omitted-term controls and both grids with Python stages forbidden on native. |
| Same, THG fallback and invalid configurations | Require the correct reason per grid, native agreement with no Kerr, explicit active H2 signal versus both terms disabled and off, original O2 and H2 exceptions, invalid booleans and vacuum agreement without vibration. |
| `test_plasma.py`, Julia and component tests | Retain 15 solve combinations across eight cases. Split out Python-only components to eliminate repeats per backend. Four distinct drives cover ADK, PPT, preionisation and finer grid. Three byte-identical ADK reference tables (Kerr, THG and order variants) and their Python components must equal the ADK control. Keep rates, fractions, current, two same-input integrals, conditioned polarization and 100-digit control. |
| Same, effects, selections, output and rejection | Keep omitted plasma, Kerr and THG, preionisation and ADK/PPT controls. Check default Ar with omitted keyword, None, true, explicit and constructed models. Read back both NPZ files and distinguish five molecular defaults and custom rates. Keep nine invalid combinations. Require valid counts, actual retry and matching saved fields from both adaptive runs. |
| Same, components and callbacks | Require one callback, detached inputs and all returned arrays, analytic constant-rate fraction, zero-field boundaries and independent repeated trapezoids under full preionisation. Retain shape, sign, type, finiteness and exception identity cases. |
| `test_native_plasma.py`, ADK options, nonuniform PPT, native dispatch | Keep four averaging/occupancy pairs. Require real zero output and changed results when toggling either option. Check the nonuniform table with removed zero-rate knot, both signs, direct threshold and clamp values and repeated private calls. Keep stage, window and component traps for both explicit and automatic ADK/PPT. |
| Same, fallback and private validation | Keep five unsupported direct, scaled or custom rates. Check both the actual custom execution path and a difference from unmodified ADK. Distinguish invalid tags, scalar controls, ADK coefficients and PPT samples. Require a positive deterministic retry. |

[Focused command](#2026-12-28--standalone-installed-fixtures-and-solvers)
`capillary real_capillary plasma native_plasma raman_capillary` passed
139/139 in `native-cap-3.log`. Earlier `native-cap-2.log` and
`native-plasma-1.log` had three additional redundant component comparisons.
Setup error ≤3.92e-14 including phase, RHS ≤1.57e-14 and β₁ ≤8.00e-15.
Single intervals ≤2.24e-16. Standard fixed, adaptive and public solves
≤7.36e-10. Conditioned polarization errors ≤3.09e-12 with bounds
≤2.26e-9. The severe trial rejected 20 steps in Julia, 23 native and
27 Python. Trajectories differed by 1.45e-7 and 1.28e-7 against 1e-6.
Step counts are diagnostics. The acceptance rule checks rejection and
trajectory agreement.

### 2026-12-28 — Standalone ADK and PPT rates

| Case | Decision and discrimination |
|---|---|
| `test_adk.py`, independent ADK | Check five constants once. Preserve `export_adk_oracle.jl`'s 16 materials × threshold × cycle averaging × occupancy. Verify every identity, potential unit and 91-point signed sweep including adjacent floats at threshold. Check exact physical zero and distinguish the Julia threshold-free NaN. Require positive onset and resolved rate parity. Keep a separate spacing bound and require underflow samples. |
| Same, decimal, symmetry, invalid setup | Keep 100-digit hydrogen at three strengths, sign, multiplicity and averaging effects, array ownership, invalid, empty and repeated calls. Distinguish type from range for eleven invalid setups. Move the repeated invalid potential unit check to a single fixture-free case. |
| `test_ppt.py`, independent PPT, numeric setup, option effects | Keep ten materials and ten Ar variants from `export_ppt_oracle.jl`. Verify the 75-point symmetric sweep, wavelength, 1.5 × suppression field and both polarizability units. Require resolved positive rates, exact Python zero and exported omitted-zero marker. Keep explicit l=2 and nine controls including tight series convergence. |
| Same, phi | Preserve m=0,1,2, the refined Julia quadrature and independent 100-digit change of variables on both sides of 26 and up to 100. Enforce axis, origin, signed order, invalid values and isolated precision. |
| Same, same-sample, refinement and nonuniform | Keep independent 1,024-node construction, spline parity, threshold and clamp, off-node refinement through 65,536 and a separate nonuniform grid with an interior zero-rate knot removed. Mutate both inputs and returned nodes, then require exact recovery. |
| Same, parameters, corruption and occupancy | Split numeric cache from callable tests. Preserve warm-hit trap, model and grid key controls, bad bytes and changed finite sample. Require nonzero corruption target, all repaired samples and a subsequent hit. Verify uncached callback order, empty scratch, original errors and invalid results. |
| Same, invalid options, tables and convergence | Check eleven specific option exceptions, invalid fields, shapes, materials, orbital order and table entries. Add lower/upper size and maximum-field guards. Require explicit series exhaustion and preserve empty and owned outputs. |
| Same, two concurrent writers | Synchronize at publication after independently reading both complete temporary archives. Require distinct sibling sources, one destination, no leftovers and exact cold and warm arrays. Bound barrier and result waits. |
| Same, temporary and persistent contention and unrelated errors | Keep all three transient and persistent Windows codes and three unrelated errors. Replace only the package module's OS/time references. Require the exact delay sequence, eight attempts on exhaustion and the final distinct exception. Verify prior bytes, cleanup, reuse and immediate unrelated failures. These are injected errors on Linux. |

[Focused command](#2026-12-28--standalone-installed-fixtures-and-solvers)
`adk ppt` passed 82/82 in `native-rates-1.log`. ADK resolved errors
≤7.78e-16 and decimal ≤1.06e-14. PPT rates ≤1.36e-14 and independent
table ≤5.47e-14. Smallest option effect 2.25e-5. Refined phi error
≤1.34e-15. Same-sample spline errors were zero. The default-size
off-node error was 2.61e-13.

### 2026-12-28 — Profile and mixture checkpoint

| Installed cases | Decision and evidence |
|---|---|
| `test_profiles.py` and `test_mixtures.py`, shared setup | Consolidate the four-position physical comparisons and stage replay in `_profiles.py`. Register assertion rewriting in `conftest.py`. Check species, dispersion, density, area, loss and phase. Verify the arguments and consume all 22 fifth-order or 17 fourth-order samples in order, including repeated positions. |
| Profiles | Keep all 41 named variants and require the four public entry points. Check both grids, pressure knots against independent interpolation, density refinement, callback ownership, invalid gradients, cleanup, vacuum and loss clamps. Retain the profile and limits exporters as independent references. |
| Mixtures | Keep the 41 named mixtures, 16 native variants, species controls, density-equivalent Ar split, single-species controls, backend traps, model defaults and error paths. Isolate cache state and clear setup calls before checking callback order. Keep the mixture exporter and trajectory comparisons. |
| Mixed plasma refinement | Run the fine solve once in `test_mixed_plasma_gradient_adaptive_refinement`. Coarse error 4.19e-6 exceeds the 1e-6 limit. Keep it as a diagnostic. The intermediate and fine errors were 5.74e-7 and 8.41e-8. Require the fine result to pass. |

[Focused installed checks](#2026-12-28--standalone-installed-fixtures-and-solvers)
passed 72/72 in `native-profiles-2.log` and 90/90 in
`native-mixtures-1.log` with no skips. The [Hilbert test correction](#2026-12-28--raman-hilbert-edge-bins)
is still pending in the checkout. Resume there before gradient batching.

### 2026-12-28 — Portable Hilbert recheck

`portable_hilbert_has_correct_intensity_and_reuses_inputs` now drives
bin 31 of 64 with amplitude 0.3 alongside DC, a fundamental and third
harmonic. Compare all samples to the analytic quadrature sum at four
phases including a return to the first input. Both real and imaginary
terms must contribute. Poison the destination each time. The earlier
expectation for bin 32 was wrong. Keep the [edge probes](#2026-12-28--raman-hilbert-edge-bins)
as a separate discrepancy with Julia. The Rust doc comment now states
the actual mask. Six portable cases passed with the 1e-13 intensity
limit in `rust-portable-2.log`.

### 2026-12-28 — Gradient batching

| `python-native/tests/test_gradient_batching.py` | Decision |
|---|---|
| Stencil positions, invalid results, public derivative and custom mode | Check explicit offsets, one batch, native scalar values, wrong rank including a same-size column, nonfinite entries, callback position and strictly ordered nine- and seven-point stencils centered on the requested frequency. |
| Eligibility and other orders | Keep every constant, rise, multi, mixture and callback variant. Probe two positions **inside** the fibre, including a flat callable. Forbid caching on the scalar path and check the full sample counts for orders 0, 2 and 7. |
| Complete transport and operators | Force scalar differentiation and uncached material spectra from construction. Compare β₁, the full operator at six positions including a knot and the clamped exterior, and six Ar, Ar/Ne and N₂ trajectories with both grid types. Require a changed operator, nonzero final signal, variable Python dispatch and identical accepted positions and counts. |
| Nonlinear callback | Isolate both solver traces from construction, check full field shape, gas, interior stage, overshoot, changing densities and metadata. Fail on call three and require original exception identity and immediate termination. |
| Spectrum keys and gradient reuse | Verify immutable independent data, shape and one-ULP misses, old-key reuse, exactly one silica and two gas computations per model, strict intermediate index ordering and recovery after a returned array is poisoned. |

[Focused installed command](#2026-12-28--standalone-installed-fixtures-and-solvers)
`gradient_batching` passed 28/28 in `native-batch-1.log`.
Six field errors were zero at a 1e-13 limit. The smallest operator change
was 0.13669.

### 2026-12-28 — Radial projection overflow

On the installed wheel, construct `_native.ModalPoints(16, 1, False,
[1.]*32, [-1j]*16, .1, .2)`. Pass a 16×1 complex field of ones, a
31×1×1 real matrix and 31 unit Jacobians to `project_radial`. With
a unit matrix all entries are finite. Fill the matrix with 1e80.
The unweighted private call returned 496 nonfinite values. With
31 unit weights the binding raised `ValueError`. Feeding the
unweighted result through `quadrature.integrate` also raised
`ValueError`. No public trajectory failure was observed. The
[private boundary](BACKLOG.md#standalone-radial-projection-overflow)
is a product follow-up. Reproducer and output are `project-edge.py`
and `project-edge.log` in the local evidence directory.

### 2026-12-28 — Spatial projection and native points

| File and cases | Decision and discrimination |
|---|---|
| `python-native/tests/test_spatial.py`, seven cases from `export_spatial_oracle.jl` | Check names, coordinates, number of modes, orientation, taper, input signal, edge, normalization, synthesis and nonlinear nodes. At each position check the coarse, fine and refined Julia and Python projections against the refined Julia solution. Verify the global complex error norm, tolerance and evaluation budget separately. |
| Analytic controls | Keep HE11, HE22, TE01 and TM02, Cartesian and annular normalization, generic β, attenuation and first dispersion, orthogonality, full versus radial, polarization and transfer. Off-diagonal transfer was 0.47854 for both integration domains at a 0.1 floor. |
| Integration and pilot | Keep both independent complex rules, component versus global tolerance, scaled extremes, subdivision retries up to the limit, invalid estimates and error, changing arrays, domain mismatches, bad options and exhaustion. Compare the radial pilot at 1, 12 and 42 frequencies to the analytic answer and the independent integration path. Check counts, retries, invalid values and a nonpilot rule. |
| Ownership and callback errors | Change positions and supplied arrays, retain and overwrite external copies, check the next invocation, original exceptions from each mode method, invalid outputs and collection after twelve constructions. |
| `test_native_points.py`, array and dispatch cases | Cover both grids with scalar, vector, Raman and mixture inputs, zero, changed inputs, bad shapes throughout, lifetime after collection, read-only and strided input. Trap Python temporal evaluation on supported automatic cases. Require unsupported settings to retain the correct path. |
| Independent Julia cases | Keep all eligible native adaptive trajectories with actual point and projection engines. Require nondefault node, RHS and dense checks at 1e-13 or the documented trajectory tier. Share the identical default node and interval controls with the radial cases under the equality checks in `test_modal.py`. |
| Projection, GK21 and errors | Check invalid construction, dimensions, zero, one, 32 and 33 nodes, equal radii with distinct matrices, one-ULP misses, repeated batches, real/imaginary signed reductions, original evaluation budget and retry via the live projector. Fail on overflow through the weighted binding and integrator. Confirm reuse. Preserve the [raw binding reproducer](#2026-12-28--radial-projection-overflow). |

The [focused command](#2026-12-28--standalone-installed-fixtures-and-solvers)
using `oracles-verified` and `-W error` passed 54/54 in
`native-spatial-3.log`. Largest normalization, synthesis and node errors
were 1.32e-15, 4.93e-16 and 1.26e-15 or less. Projection errors were
below 1e-14. The worst coarse and fine Julia refinement differences
were 4.25e-7 and 1.43e-14 or less, within 1e-4 and 1e-9. An earlier
nonfinite fixture itself emitted a warning during construction.
Supply infinity directly. The preliminary point run passed 68/68
(`probe-points-1.log`, earlier Rust hashes). Use the full installed
gates below for final provenance.

### 2026-12-28 — CPU and threaded checkpoint

`python3 test/validate.py --all --max-workers 3 --log-dir "$o/final-cpu"`
passed in `final-cpu/20261228T110325Z-6ov890rp`. The package used
the checkout release library. All 139 Julia items ran, with 2,653
nested sets, 15,146 passing assertions, 44 skips and zero broken
assertions (`final-cpu-sets`). These are 43 device skips and the
single-thread guard. Running `test/run_group_bucket.jl` for
`test_transmodal_julia_threading.jl` in `sim_multimode` with
`JULIA_NUM_THREADS=4` passed 23/23 in `final-threads.log`. Cargo
passed 103 unit, seven build-policy and one process case. The
ignored subprocess entry is invoked by its parent. The HDF5-specific
runner passed seven unit and one multiprocess case.

### 2026-12-29 — Modal propagation and callbacks

| Case or fixture under `python-native/tests/` | Decision and failure it detects |
|---|---|
| `_checks.py`, `_modal.py` and `conftest.py` | Remove dependencies on collected test modules. Register shared assertions. Reject wrong length, nonfinite or missing real/imaginary columns. Read Julia vectors in column order. Verify all 45 export names against the actual grids, pulse, species, modes, THG, polarization, loss, plasma, Raman and numerical controls. |
| Fixed interval, transport and Julia exporters | Replace position dictionaries with ordered replay of every stage including repeats. Require 22 or 17 samples for fifth or fourth order, 12 nodes per dimension and correct Cartesian or polar coordinates. Check both accepted endpoints and all seven saves. Require actual solver, quadrature, point and projection engines. Keep the independent Julia modal and callback exporters. Cartesian interval files omit the z vector. Check the prescribed grid to four epsilons for every case and compare to the exported grid too wherever present. |
| `test_modal.py` independent cases | Keep all 45 Julia setups plus the six native scalar averages. Call actual native real and envelope RHS and dense paths in the latter. Check three density, operator, node and RHS samples, budgets and full fixed/adaptive fields. Use same-input and high-precision controls for cancellation in plasma current. Verify all 18 feature differences exceed 1e-5. The smallest was 1.963e-5 for the plasma mixture. |
| Duplicate default controls in `test_modal.py` and `test_native_points.py` | Compare every nonadaptive radial reference with the corresponding default export on both grids, including metadata. Keep the radial node, interval and fixed controls once per applicable backend. Retain separate default adaptive calls without overriding the public solver or spatial defaults. |
| `test_modal_quadrature_refinement[full-plasma-real]` | Merge into `test_independent_modal[full-plasma-real-python]`. The default solve uses the same Python points because of plasma. Reuse it for the GK21 refinement. Preserve the automatic selection check, both GK21 bounds, independent GK15 RHS, counts and trajectory. Keep the other two refinement cases for their distinct automatic Rust point paths. |
| Remaining modal units | Preserve whole-array, propagated, data and multimode pulse assignment, complex phase and energy of both axes, mapping aliases, scalar precedence, normalized custom modes and dispersion, range errors, invalid methods and arguments, scalar plasma limit, rates, original exceptions, release after GC and file output. Check actual positions, poisoned arrays, independent returned memory, invalid dimensions and HE1 orthogonality before accepting the fast setup. |
| `test_callbacks.py` numerical cases | Retain three GNLSE kernels, independent causal convolution, full arrays and grids, four scalar/modal Kerr cases, twelve modal replacements with species interactions, three vector plasma replacements and both Cartesian cases. Disable the built-in term, check context and actual execution, compare to Julia and remove the callback in separate controls. Verify the Cartesian density, normalization, operator, fixed and adaptive profiles, and distinguish missing Kerr and frozen profiles. |
| Callback boundaries and teardown | Check immediate failure and identity, invalid callables and results, empty response selection, serial order and callback counts, no repeated pressure lookups, independent arrays through mutation, retained references and nested solves. Keep the original scenario on both field representations. |

The focused runs on 2026-12-28 used the local installed wheel.
`native-modal-unit-1.log` passed 44. `probe-modal-a.log`,
`probe-modal-b.log` and `probe-modal-plasma.log` passed 29, 23 and two
respectively across the consolidation. Full-plasma default and refined
errors were 1.12e-10 and 1.60e-14. The plasma mixture trajectory
differed by 2.05e-8. `probe-callbacks-1.log` passed 48 and exposed the
two missing Cartesian position files. Both passed after the correction
in `probe-callbacks-2.log`. All 15 additional effect controls passed in
`probe-callbacks-3.log` with minima 0.799 for Kerr and 0.1825 for plasma.
The probes used an earlier export with matching Julia files and earlier
Rust hashes. The final source-matched reports supersede those probes.

### 2026-12-29 — Offline examples and inventory safeguards

| Example or helper | Decision and failure it detects |
|---|---|
| `test_python_native_validation.py` and `installed_smoke.py` | Update the inventory check after extracting `oracle_root`. Read literal calls through Python syntax and count exporter and example names including duplicates. Keep each independent example’s output and run subsequent examples after a failure. Fail the aggregate with its original cause. Exercise failed first/last and passing middle scripts and reject optimized Python. Check the installation prefix, library inventory, Julia absence and a positive finite high-precision rate factor. |
| `solver_analytic.py`, `variable_solver.py` | Check the prescribed positions and field dimensions independently of the returned grid. Retain the exact complex solution, rejection and stepper, and the endpoint formula and three first-order refinements. |
| `gnlse.py`, `pulses.py`, `real_pulse.py` | Isolate the Raman model change on top of both nonlinear controls. Verify each supplied spectrum and the independently phased delay, coherent input sum, positive energy and real FFT round trip, plus phase sensitivity. |
| `capillary.py`, `carrier_capillary.py`, `plasma_capillary.py`, `raman_capillary.py` | Keep the distinct native and Python dispatch, Kerr and THG controls, carrier representation, ADK/PPT paths, local table and both molecular grids with and without plasma. These detect different fallback and missing-response errors. |
| `molecular_raman.py` and `ppt.py` | Reject empty or inconsistent oscillators for six gases, check causality and pressure response. Require a cold table, warm hit and pointwise positive-rate agreement with the direct calculation as well as the norm. |
| `profile_capillary.py` and `mixture_capillary.py` | Separate the taper, pressure and combined effects on both grids. Keep Ne-off and response-off controls, native versus Python parity and exact saved spectra and species. |
| `custom_mode.py`, `modal_capillary.py`, `custom_response.py` | Check normalized fields and dispersion, actual fallback, both seeded modes, circular relative phase, unseeded HE12 transfer against a linear control, live custom Kerr calls and additional delayed response. |
| `output_processing.py` | Validate z, t, ω, field axis order, grid type and consumed solver metadata in addition to exact NPZ and sliced HDF5 fields. Compare the inverse FFT and require nonzero total energy. |
| Both `python/examples/` scripts | Run the original lengths with noise disabled for reproducibility. Verify all positions, dtype, finiteness and evolution before writing. Reopen each NPZ and verify keys, field and positions exactly in a temporary output directory. |

The inventory refactor first failed `tooling-recheck-1.log`.
All 25 module cases and all 127 tooling cases then passed in
`tooling-offline-green.log` and `tooling-recheck-2.log`.
`smoke-examples-1.json` records 17/17 with Python isolation, warnings
as errors, Linux network namespace and empty toolchain PATH. All 16
gases and 16 ADK materials passed. Model difference 0.004234, HE12
relative amplitude 0.000385 versus zero, delayed effect 1.101e-5.
The real Julia bridge used the checkout and local Rust library.
`run-bridge-examples.py` and `bridge-examples-1.log` record 4097×5
and 16384×201 fields, both native, with relative evolution 0.13065
and 1.39087. The earlier temporary wheel directory no longer exists.
The replacement build is recorded in `build-29.log`.

### 2026-12-29 — Executable module documentation

`docs/make.jl` now runs `Documenter.doctest(Amalthea; manual=false)`
before the page build. The original run logged six failing blocks in
`doctests-before.log`. Four had consecutive prompts without required
separators, two used unbound names. Verify the docstrings independently
of which pages include them.

| Module function | Decision |
|---|---|
| `Amalthea.set_fftw_mode` | Import the package. Require the named FFTW flag and restore the original setting in a finally block. |
| `Maths.linterpx` | Keep an exact inverse interpolation for 2x = 0.5, using the exported module. |
| `Scans.chunks` | Check uneven round-robin membership and order directly, avoiding Julia-specific type rendering. |
| `PhysData.dispersion` | Keep 400 nm BK7 in fs²/mm and round to six decimal places for portable display. Measured 122.0363210721815. |
| `Fields.gauss_beam_init` | Keep both HE11 and HE12 coupled fractions for a waist of 0.64a. Measured 0.98071312 and 0.006182622. |
| `Modes.overlap` | Use the mode root and the available Bessel function. At 512 samples the trapezoid error was 2.37e-6. At 16,385 it was 2.31e-9. Keep the original approximate-unit target. |

`docs-values.log` and `doctests-trial.log` record the numerical probes
and standalone preview. With Julia 1.12.6 and the local docs environment,
`docs-local.log` passed the Documenter package check and rendered
27 HTML files to `docs-local-build/`. The local driver executed the
checked-in make script through rendering, omitting deployment and
selecting a temporary build directory. It verified the checkout path
and restored FFTW mode. The temporary doctest renderer warned about
remote branch detection. The site build specifies the main branch.

### 2026-12-29 — Criterion benchmarks and symbolic references

These are auxiliary correctness probes. They contribute no Cargo unit
or integration test count. Keep all 36 size/algorithm combinations.
Use `cargo test --release --locked` in `amalthea/` with one `--bench NAME`
for each of the six targets below, CPU build, empty Rust flags, the
Julia FFTW library in `AMALTHEA_FFTW_LIB` and a separate target directory.
Both `bench-baseline-29.log` and `bench-guards-29b.log` have 36 successes.
The baseline exercised the loops without validating their results.
No performance conclusion follows from test mode.

| Target and sizes | Decision, independent check and failure control |
|---|---|
| `diffraction_bench` 64, 256, 1024 zeros | Improve. Vary the imaginary component, reject identity, reverse the summation order and check every row within 1e-12. Check the inverse as well. The first 63-point trial at 1e-3 failed (`bench-guards-29a.log`). See the calibration below. |
| `dispersion_bench` 512, 2048 | Keep the degree-eight interpolation of a quadratic. Check the analytic value, slope and curvature at every frequency to 1e-10. A discarded result could be optimized away. Consume the actual triple. |
| `raman_bench` 1000, 4000, 16000 | Verify equilibrium at the first sample and the entire damped, constant-intensity solution within 1e-11 of the steady-state scale. The solver resets each call. Keep the measured output live. |
| `stepper_bench` 512, 2048 | Replace unbounded decay and ignored return values with untimed priming of a fresh field and FSAL state. Time the second step from 0.1, require acceptance and a finite positive proposal. Compare every value at 0.2 with exp(−0.1) to 1e-10 outside timing. |
| `exp_linop_layout_bench` 2000, 8000, 16000 × both layouts × two operations | Keep interleaved and split data, compare both complex rotations to 1e-14 and check norm preservation and a nonzero rotation. Check each reduction against the closed-form sum of squares to 1e-13. |
| `raman_fft_r2c_bench` 1024 through 65536 by powers of two × two transforms | Consolidate causal response and input generation. Separate inverse destinations prevent reuse of the previous unscaled convolution. Check the known first nonzero convolution term, full normalized difference including imaginary residual below 1e-12 and unchanged source buffers. |

`qdht_probe.rs` and `qdht-reference.py` in the evidence directory use the
release rlib and independent SciPy J₀ roots, J₀ and J₁. For the three
sizes, the Rust round trips have relative errors 0.001163, 0.0009801
and 0.0009384. The SciPy versions give 1.99e-10, 1.54e-12 and 8.93e-14.
The Rust forward fields differ from SciPy by 0.0005951, 0.0005093
and 0.0004950. See `qdht-probe.log` and the
[known approximation](#2026-12-27--rust-numerical-tests). The standalone
constructor has a two-term large-argument Bessel approximation. Use
1.2e-3 for the first round trip and 1e-3 for the others, with the
strict independent matrix product on all three. The Julia path supplies
its own matrix. No production solver, exported function, existing
numerical limit or frozen measurement changed.

**Symbolic generator.** `test/symbolic_marcatilli.py` used the removed
`scipy.pi` alias (`symbolic-old.log`). Use `math.pi`. Keep all three
model cases, the two higher reduced orders as diagnostics, and the
independent symbolic differentiation. Ran the script with SciPy 1.18.1,
SymPy 1.14 and mpmath 1.3, then `python3 "$o/check-symbolic.py"`.
All 23 consumed values in `test/test_capillary.jl` met their original
limits. Maximum relative discrepancy 3.775e-15 in `symbolic.log`.

### 2026-12-29 — Envelope resolution

**Improve** `test/native_raman.jl`, in the existing rotational and
envelope Raman item. Keep the original N₂ envelope comparison at its
2e-5 trajectory bound. Add a second time resolution at the same physical
window, launch spectrum, gas, Kerr control, distance and step. Require
eight times the temporal resolution, decreasing error, 1e-7 for the
first step and 1e-6 for both the accepted field and requested distance.

- `fixture-refine.jl` reduced the propagation interval by factors 2,
  4 and 10 at all three grid sizes. In `fixture-refine.log`, the small
  requested-distance discrepancy remained 1.25018e-5. In contrast,
  halving the temporal spacing in `fixture-sdo.jl` reduced the discrepancy
  about fourfold at every refinement through 32×. See `fixture-sdo.log`.
- The initial exact-centre comparison hit a power-of-two boundary.
  `raman-resolved-1.log` records two dimension errors from assuming
  identical padded frequency arrays. Compare frequencies and scaled
  amplitudes on both sides of the FFT wrap and the full norm to catch
  energy leaking into the extra bins. No interpolation of one result
  onto the other is necessary.
- The Julia Rust bucket for `test_native_raman_env_rotational.jl`
  passed 135/135 in `raman-resolved-2.log`. The coarse first-step,
  accepted and requested errors were 2.508e-6, 1.499e-5 and 1.250e-5.
  With the finer time spacing they were 3.900e-8, 2.332e-7 and
  1.944e-7. The fine Julia feature effect was 7.035e-4. Keep the
  original coarse performance fixture excluded from general timing.

### 2026-12-29 — CPU benchmark and upstream controls

Keep separate checks for the default public path and a forced backend.
The following evidence validates the code paths and numerical results.
The trials ran alongside other work and carry no speed claim.

| Program and cases | Decision and evidence |
|---|---|
| `test/benchmark_native_default.jl` | Improve. Check both loaded paths and fresh public dispatch. Run a separate Julia calculation with native rates disabled. Require the two PPT handle states to differ and the launch and linear arrays to agree. Check the first accepted step below 1e-13 and all five 50-step trials at the expected distance below 1e-6. Reject invalid durations. The nonlinear control measures Kerr at low field. High-field plasma activity is covered in `test_native_phase2.jl`. The initial probe `check-default-1.log` shared rate setup. With independent setup, `check-default-2.log` has 3.9121e-22 first-step error, 7.5655e-20 maximum final error and 3.9666e-5 Kerr effect. |
| `test/benchmark_julia_vs_native.jl` | Improve. Clear stale dispatch and inherited backend switches. Verify both selected steppers, positions, field rank, finite evolution and every Julia/native field pair. Two trials per side, maximum error 2.4623e-10 against 1e-6 in `check-pair-1.log`. |
| `test/performance_audit/public_case.jl`, `run_public_benchmark.jl` and `run_upstream_public_benchmark.jl` | Consolidate the two public inputs and controls while retaining one imported implementation per process. Keep the original Phase C reconstruction and the published v1.0.3 input distinct. Require deterministic input and actual solver output. The upstream call has no fork dispatch marker. |
| `run_public_matrix.py` | Improve. Check saved field length, path, backend, timing and actual fork stepper before comparing the last selected pair. `public-29.json` preceded consolidation. Final Rust errors were 1.8947e-12 and 3.6798e-10. Pinned upstream errors were 1.7343e-5 and 1.2932e-3. Both reports correctly reject upstream at 1e-6. See `public-ref-29.json` and `public-readme-29.json`. |
| `probe_upstream.py` and seeded noise fixtures | Improve. Use identical input-noise semantics in both projects. Keep independent radial and mode-averaged real and envelope probes. Require aligned shape, finite nonzero reference and progress at the same raw-state measurement. See the restart check below. |
| `diagnose_modal_cubature.py` | Keep scalar and general modes × all three sizes × four cubature budgets, with independent raw field checks. All 24 pairs were measured in `modal-cubature-29.json`. Small relative RHS errors stayed below 5e-16. Medium and large scalar minima were 3.43e-6 and 7.07e-5. General-mode minima were 2.31e-4 and 4.06e-4. Tighter budgets alone did not restore small-grid agreement. |

**Commands.** Run Julia with `--startup-file=no --project` and one
Julia, OpenBLAS and OMP thread. Supply the destination as the positional
argument to `test/benchmark_native_default.jl`. Use
`AMALTHEA_BENCHMARK_TRIALS=2` for `test/benchmark_julia_vs_native.jl`.
For each of `phase_c_reconstruction` and `readme_v103` run
`python3 test/performance_audit/run_public_matrix.py --config NAME --minimum-samples 1 --maximum-samples 1 --output FILE --upstream-project "$b/upstream"`.
Run `python3 test/performance_audit/diagnose_modal_cubature.py --output FILE`.
The separate upstream checkout uses Git archive
`0a52ffbba6d5dd6820bb3dc3c300b8b38d724214`, the frozen upstream
manifest and an isolated depot.

**Seeded real-field follow-up.** In `probe-noise-29.json`, three
pairs differed by at most 1.393e-10. The real-mode average differed
by 3.8234e-5. The clean and seeded launch probes in `noise-launch.jl`
and `noise-summary.py` showed that the first step differs by 2.365e-5
in both cases. `noise-rhs.jl` and `noise-rhs-diff.log` record 1.108e-15
for the initial derivative and below 1.6e-15 for stages two through
seven. After the step the first slot can hold the FSAL derivative.
Using a single common set of saved stages, `compare-stages.py` in
`compare-stages.log` reconstructed the fork with the fifth-order
weights to 5.16e-17 and pinned Luna with the embedded fourth-order
weights to 3.63e-16. Interchanging the weights reproduces the
discrepancy. This isolates the first-step difference on this fixture.
It does not explain every difference in the public runs. Keep the
comparison failure and both methods intact.

### 2026-12-30 — Manual examples and failure reporting

**Improve** the optional `examples/low_level_interface/run_all.jl`.
The old walker started at the examples root, included its own source
and only warned after a failure. It could also reuse a previous global
definition or output file. `demos-negative.jl` exercises the original
function on a temporary tree. It returned success after an intentional
error, then executed the later script (`demos-negative.log`). Walking
the original root also found the runner. Directly invoking a recursive
batch is unnecessary to establish that defect.

- `ExampleRunner.scripts` now lists 53 scripts in sorted order across
  both interfaces. It excludes the runner by filesystem identity.
  `run_all` fails on an empty list and reports all failures at the end.
  Each demonstration runs with the active Julia project in a fresh
  process. Its working directory and script directory are temporary.
  Copy the adjacent PPT CSVs. Pass no launcher arguments to the scan.
  Preserve interruptions and the demonstration's own plotting calls.
- Keep the ten shortened physics runs as the automated simulation
  coverage. `test/test_examples_smoke.jl` also parses every discovered
  script. The per-path syntax cases are in the nested Julia register.
  Execute a tiny script in a real child process, check access to local
  data and verify that input data and the original directory are intact.
  Exercise two failures separated by a success, require both names and
  verify removal of every working directory.
- The `examples` bucket passed 166/166 in `manual-30.log` with these
  controls. The optional demonstration suite has 43 low-level scripts
  and 10 simple-interface scripts. Syntax checks do not establish
  completion of all 53 simulations or validate the appearance of plots.
- Ran three unshortened scripts using the real entry point in a temporary
  copy of their subtrees with the package project, PyPlot 2.11.6,
  GSL 1.0.1 and `MPLBACKEND=Agg`. In `demo-batch.log` the PPT script
  failed, `basic_modeAvg.jl` and `simple_interface/gnlse_sol.jl` both
  completed, and the batch returned 1 naming the first failure.
  All three completed with exit 0 in `demo-batch-2.log` after the
  correction below. No GUI package was added to the automated gate.

### 2026-12-30 — Direct PPT inputs and plot checks

**Product finding.** `Ionisation.IonRatePPT(Ip, 800e-9, 1, 0)` turns
the charge state into a float but passes the integer default for
`Δα` into a typed `Float64` slot. With `Ip = 12.063 * PhysData.electron`,
omission and explicit integer zero both raise a method error on Julia
1.12.6. `Δα=0.0` and `missing` agree on the four positive fields
7, 10, 20 and 40 GV/m, including cycle averaging. See `ppt-direct.jl`,
`ppt-direct.log` and the [library follow-up](BACKLOG.md#direct-ppt-polarisability-default).
Keep the intended zero Stark correction explicit in both oxygen calls in
`examples/low_level_interface/PPT_ionisation_rate/PPT_ionisation_rate.jl`.

**Improve** the `Ionisation` item in `test/test_ionisation.jl`. Preserve
its existing 85 checks and add 58 based on the manual comparison.

| Cases | Failure control and result |
|---|---|
| Raw oxygen rate | Positive increasing values, explicit zero versus missing, and the analytic cycle-average ratio at all four fields. The latter catches an ignored cycle option. Relative limit 1e-13. |
| PPT auxiliary function for m = 0, ±1, ±2 | Independent QuadGK integral with bounded exponential, exact zero, x = 0.001, 1, 8, 26, the next representable value and 52. Check integration uncertainty at 2e-13 and rates at 1e-12. The probe found at most 2.887e-14 relative difference. This checks Dawson, hypergeometric and large-argument quadrature paths. |
| 1800 nm helium sum | Compare all six visual settings at five intensities from 10¹² to 10¹⁶ W/cm² with a 1e-12 calculation. Maximum errors decreased strictly from 0.965 to 0.004182. Require visible separation at the coarse setting and less than 0.005 at the finest. The stopping rule bounds the last increment, so the sum can have a larger remaining tail. |

The first focused `physics` run passed 142 checks and errored on
`diff` of a tuple. Use a vector for the six values. The corrected
bucket passed 143/143 in 38.7 s. See `direct-ppt-30.log` and
`direct-ppt-30b.log`. The library constructor is unchanged.

### 2026-12-30 — Performance fixture safeguards

**Improve** the CPU correctness and timing programs under
`test/performance_audit/`. Preserve frozen reports and the historical
qualification of the inputs. Retain diagnostic failures in each new
run. No speed comparisons were accepted from the audit trials.

| Programs and tests | Distinct failure each group should catch |
|---|---|
| `fixtures.jl`, `workloads.toml`, `check_fixture.jl` | Require the intended geometry, independent controls, an accepted trial with progress, equal terminal intervals and output at the requested position. Track errors at both positions. A rejected first trial can leave both solutions identical to the input. A feature-off control guards against an inactive native term. Keep every workload and size. |
| `run_correctness.py` and `test/test_performance_audit.py::FixtureChecks` (4 methods) | Require the step, worst solve error and both feature separations, with independent ceilings. Test mismatched IDs, missing or duplicate fields, false status, crossed thresholds, timeout output and checkpoint corruption. Current runs require schema 2. Version 1 is readable for historical analysis. |
| `audit_checks.py`, `run_sample_core.jl`, `run_matrix.py`, `run_public_matrix.py`, `diagnose_modal_cubature.py` and `FieldChecks` (4) | Consolidate the raw complex field readers and relative error calculation. Check scale, truncation, nonfinite and zero reference inputs, path, field shape, actual backend, threads, step counts and interval. Reject stale dispatch even with a valid saved array. Retain independent public and internal comparisons. |
| `capture_baseline.py`, `probe_upstream.py`, `run_apple_quick_test.py` and `Checkpoints` (3) | Default to separate local evidence. A dirty runtime, incorrect revision, missing implementation, failed probe or stale checkpoint cannot certify a baseline or equivalence. Verify both a reusable pair and a pair that needs fresh measurements. |
| `validate_inventory.py`, `analyze_matrices.py` and `RecordedEvidence` (2) | Check the 49 workload identities and all 147 shape rows. Reject duplicates, incorrect types, incomplete or unstable timing pairs and missing numerical agreement. Keep archived exploratory failures available. |

Added all 13 methods to the benchmark policy job. Local
`python3 test/test_performance_audit.py -v` passed 13/13. The four
successive negative runs had 8 failures and 12 errors, 10 and 1,
14 and 0, then 16 and 13. The errors include calls to helpers missing
from the old scripts. The corresponding corrected runs passed 6, 8, 10
and 13 methods. See `perf-{guards,reports,current}-{red,green}.log` and
`perf-safeguards-{red,green}-30.log`. See also the
[earlier public comparisons](#2026-12-29--cpu-benchmark-and-upstream-controls).

**Independent rechecks.** Use the programs above with `python3` from
the repository root. The files below are in the local audit directory.

- `capture_baseline.py --output FILE` saved `capture-30.json` and
  rejected both mismatched revisions and the dirty runtime. The
  three full frozen correctness gates validated. The incomplete
  `correctness-checkpoint2.json` lacks a step tolerance. Of 31 raw
  matrices, 19 validated, seven failed stability or timing checks
  and five failed numerical checks. Running `analyze_matrices.py`
  on the 19 original inputs in report order reproduced all 748 rows
  byte for byte. See `refreshed-30.log` and `aggregate-replay.json`.
- `run_matrix.py --fixture modeavg_real_kerr --minimum-samples 1 --maximum-samples 1 --measurement fixed_step --output FILE --correctness-gate GATE --include-upstream --upstream-project PROJECT`
  used the new small gate and the archived Luna checkout. Rust and
  upstream errors were 1.661e-20 and 1.154e-16 against 1e-12.
  See `matrix-29.json` and its three saved fields.
- Ran `probe_upstream.py --size small --workers 2` with the same
  gate and project, one `--fixture` for each real and envelope
  `shotnoise` case in mode average and radial geometry. Both the
  first invocation and `--resume` returned 1. Only the real mode
  average differed above the limit, by 3.8234e-5. Each other
  difference was at most 1.393e-10. Only the failed pair ran again.
  Compare `probe-noise-30-first.json`, `probe-noise-30.json` and
  `noise-{before,after}-times.tsv`.

**Apple diagnostics.** Improve `apple_quick_aux.jl`, the quick runner,
`test/standalone_wheels/apple_diagnostic.py` and the seven methods in
`test/test_apple_diagnostic.py`. Count actual callbacks independently
of index, require exact values and cleanup, and check all individual
thread and build records against their summaries. A fabricated maximum,
an omitted thread or a true summary with failed rows must fail.
`apple-schema-red-30.log` had 17 failures. All seven methods passed in
`apple-schema-green-30.log`.

- The dry run with `run_apple_quick_test.py --allow-non-apple --dry-run`
  wrote `apple-quick-30.json`. A separate local copy with
  `--allow-non-apple --samples 1` exercised both portable and host-native
  builds on Linux x86_64 without replacing the active CPU library.
  Both Raman and QDHT comparisons had zero measured relative difference.
  The serial and two- and four-thread modal results were exact at all
  65 points. Two single-threaded scan workers processed eight indices
  exactly once and cleaned up. The topology record validated. The
  platform check rejected Linux as intended. See `apple-linux-30.json`.
  Native Apple Silicon execution remains hardware-specific.

### 2026-12-30 — Standalone comparison safeguards

**Improve** the two workers, `run.py`, `report.py` and
`test/test_python_performance.py`. Keep the 11 workloads in
`test/python_performance/cases.toml`. Preserve the single-core
protocol, randomized ordering and numerical and statistical limits.
Repeat setup, propagation, output and teardown in the real workers.
Reopen the HDF5 field and positions after the measured write. The Julia
file and complete standalone result have different payloads.

| Unit cases | Requirement and control |
|---|---|
| `EvidenceGates` (4) | Require enough positive samples and precision, equal nonempty shapes, finite fields, a nonzero reference and a scaled norm. Compare a complex 4/3 difference at extreme scales. Require the recorded hash, shape, dtype, exact byte length and column order. Compare installed package bytes with the rebuilt wheel. Exercise a valid file before changing it. |
| `WorkerChecks` (2) | Reset Julia's dispatch record, require actual steppers, counts and progress. Distinguish scalar resident evaluation, gradient fallback and the live callback from the requested backend alone. Check modal point evaluation, projection, quadrature, calls and convergence separately. The installed pilot recorded both Rust projections, 277 calls for Kerr and the Julia gradient fallback in `profile-paths-2.log`. |
| `ReportGates` (6) | Recompute stability from samples, require numerical and feature evidence and check every active path and its paired sample count. A failed backend used to leave two accepted ratios in the report (`report-failure-before.log`). Exercise absent, failed, incomplete, zero-progress, wrong-path and incorrectly excluded data, including deliberately false stability flags. Keep a verified positive example. Require zero accepted ratios in a smoke, unstable or failed run. |
| Gradient and historical exclusions within `ReportGates` | Preserve the current Julia gradient fallback only with the expected stepper and no Rust timings. Only the recorded historical runner hash permits the old modal metadata and two Raman ADE exclusions. Check workload, failed field limit, exclusion list, status and empty sample list. Require an ordinary current comparison to pass all its paths. |

The nine-method suite first had 21 failures and two errors, then
passed. The report additions exposed 11 failures and two errors before
all 11 methods passed. With the explicit historical exclusion test,
all 12 passed in the complete tooling run. See
`snapshot-{red,green}-29.log`, `report-{red,green}-30.log` and
`collect-tooling-30b.log`. The defaults for the 11 smoke cases retain
all controls. A single sample cannot establish stable performance.

Re-rendered all ten local Phase B records in
`.rust_test_logs/phase-b-20261225/raw/` with
`.venv/bin/python "$o/snapshot-review.py"`. Seven complete records
qualified, two retained the old ADE exclusion and the unstable
refinement produced no ratios. Removing provenance, omitting the
exclusion list or supplying a passing error for the excluded path
invalidated the corresponding record. See `snapshot-history-30.log`.

### 2026-12-30 — Parallel build policy fixtures

**Improve three Rust tests** in `amalthea/build.rs`, included by
`amalthea/tests/build_policy.rs`. Reopen the
[compiler policy review](#2026-12-27--rust-build-policy-and-queues)
after the first complete CPU rerun.

- `explicit_off_never_invokes_configured_nvcc` failed during its
  positive control. The Unix fake compiler was busy at exec
  (`ETXTBSY`). This occurred before the disabled-policy assertion.
  The rest of the seven-case target passed. See
  `complete-cpu/20261230T012606Z-2o24x6ke/cargo-tests.log`.
- Retain the distinct temporary directories. Another thread can
  start a child while a script is open for writing. Hold the same
  test-only lock across script creation and process launch in this
  case, `compiler_success_without_output_cannot_reuse_stale_ptx` and
  `strict_cuda_build_rejects_missing_nvcc`. Require a fresh invocation
  marker for the automatic fallback as well as strict mode. All
  assertions and normal test-runner parallelism remain in place.
- The original release binary with `--test-threads 7` failed five
  times in 500 invocations, each with the same OS error. All 200
  single-threaded controls passed. The rebuilt release binary passed
  2,000/2,000 seven-threaded invocations. Each ran all seven cases.
  See `policy_stress.py`, `policy-old-{parallel,serial}.log`,
  `policy-current.log` and `policy-current-parallel.log`.
  Built with `cargo test --locked --release --test build_policy`
  in `amalthea/`, CPU only, isolated target and empty Rust flags.
  `cargo test --locked` then passed 103 unit, seven policy and one
  parent case, with the child reserved for the HDF5 gate and zero
  doctests (`cpu-debug-30b.log`).

### 2026-12-30 — Recorded times and workload names

**Improve** `EvidenceGates.test_stability_requires_samples_and_precision`
and the unstable sample in `ReportGates`. **Add**
`test_measured_total_and_case_must_match_the_workers`. A true value
among floats became a one-second sample. The renderer also accepted
a 0.01 s total with 0.25 s setup and 0.75 s solve, and an unknown
workload. Each corruption left three accepted comparisons.

Require known case names and positive numeric times. Compare complete
time to the sum emitted by both workers. Keep copy and file writing
outside the total. A missing or malformed duration invalidates the
comparison while leaving the diagnostic readable. Preserve support for
one-dimensional NumPy data. When introducing timing variance, adjust
the solve component too. This keeps instability as the reason to
reject the test fixture.

`.venv/bin/python -I test/test_python_performance.py -v` first
reported four failures and three errors (`metrics-red-30.log`).
A separate NumPy vector exposed an ambiguous truth test in the first
repair (`metrics-array-red-30.log`). All 13 methods passed in
`metrics-green-30c.log`. All 470 retained Phase B samples obey the
sum exactly. The ten archive classifications and ratio counts were
unchanged in `metrics-history-30c.log`.

### 2026-12-30 — Cross-file matrix checks

**Improve** `RecordedEvidence.test_report_requires_complete_stable_pairs`
in `test/test_performance_audit.py`. **Add**
`test_cross_file_overlap_cannot_weight_a_workload_twice` and
`test_repeated_rhs_uses_the_separate_step_check`.
The old aggregation counted 70 observations for 35 distinct workloads
when given `matrix-adaptive_solve-medium.json` twice.

- Use a complete two-backend fixture. Keep five distinct combinations
  of fixture, size, thread count and measurement. Assert the actual
  2× ratio and three representative workloads in this synthetic case.
  Reject both the same file twice and a partial overlap under another
  name. Check that the earlier report is byte-identical after refusal.
- A final-field comparison must match its measured difference. Keep
  the independent step check for repeated RHS samples. An active
  Raman scratch buffer can change during calibration. Reject an
  invalid batch value or applying the RHS rule to a fixed step.
- The first run had ten failures in `matrix-red-30.log`.
  `python3 test/test_performance_audit.py -v` passed all 15 methods
  after the fix and assertion refinements
  (`selectors30/test_performance_audit.py.log`).
  Repeated the duplicate invocation of `analyze_matrices.py` with
  a fresh output. It returned 1 before creating a file
  (`dupe-before.log`, `dupe-matrix-before.json`, `dupe-after.log`).
  The 19 historical inputs still yielded the exact original 748 rows
  and all 808,503 bytes of the aggregate. See `aggregate-final30.json`
  and `matrix-refresh-30.log`.

### 2026-12-30 — Rust test dimensions and fixture cleanup

- **Improve** `test_qdht_self_inverse` and the projection helper shared
  with `test_gpu_qdht_numerical_equivalence`. Check both 63-element
  grids and the input length before pairing a matrix row with its
  samples. A short input would silently truncate a zipped product.
  Construct the Gaussian directly from the radial grid. Retain the
  independent first-root, projection and inverse limits.
- **Keep** the pointwise `1e-13` analytic-signal check on all 64 outputs
  and all four calls in `portable_hilbert_has_correct_intensity_and_reuses_inputs`.
  Enumerate the buffer directly. Remove two redundant trailing zeros in
  `forcing_coefficients_match_impulse_integrals` after comparing both
  pairs of binary64 values exactly. Format the lock error assertion.
- **Keep** the separate worker and parent in `hdf5_queue_process.rs`.
  Pass each name once and use `is_multiple_of` in the worker. The
  independent status array still uses the remainder. A child returning
  success without completing its index must fail in the parent.
- Both crates passed `cargo fmt --all -- --check`. In `amalthea/`,
  `cargo clippy --tests --benches --locked --no-deps --message-format=json`
  went from 153 to 147 distinct primary warnings. Zero remaining
  diagnostics overlapped changed lines in the audit. See
  `clippy-30{,c}.jsonl` and `lint-delta-30c.log`. With the CPU build,
  `cargo test --locked` passed 103 unit tests, seven policy tests and
  the queue parent. The worker is intentionally ignored outside the
  parent. Release discovery retained all 112 names. See
  `cpu-debug-30c.log` and `amalthea-final30c-list.log`. The mandatory
  loaded-HDF5 and CUDA executions have separate checks.

### 2026-12-30 — Offline installer and toolchain requirements

Reopen [the installation policy decision](#2026-12-26--julia-abi-and-installation).
The 15 original assertions identify host triples and build flags. They
would all pass if the installer ignored that policy and replaced a local
library. **Improve** `test/test_install_policy.jl` with 16 checks of the
actual installer on a release host. Unsupported hosts retain the policy
checks and require source fallback without a destination.

- Copy both installer files to a temporary package. Load them in a
  module before the fake crate exists. The first draft's dynamically
  constructed module lacked `include` (`installer-first.log`). A regular
  module and a call after loading the definitions fixed the setup.
  Serve distinct plain bytes and a checksum manifest from a local file
  URL with a space in the path. No uploaded artifact, network service
  or compiled stub is involved.
- Require canonical selection for both versions and legacy compatibility
  only through v1.0.0. A mismatched canonical checksum must preserve the
  prior bytes even when a valid legacy file exists. Verify the same
  preservation for a download opt-out, a checkout and a linked worktree.
- `LUNA_BUCKET_TAG=rust LUNA_BUCKET_ITEMS=test_install_policy.jl AMALTHEA_RUST_SKIP_DOWNLOAD=1 julia --startup-file=no --project test/run_group_bucket.jl`
  passed 31/31 (`installer-30.log`). `julia --startup-file=no --project "$o/installer-variants.jl"`
  exercised temporary copies via TestItemRunner. Accepting legacy too
  late, dropping modern assets, bypassing a checksum failure, preferring
  legacy, ignoring the opt-out, missing a linked worktree and ignoring
  both checkout forms produced 3, 2, 2, 3, 4, 2 and 4 failed assertions,
  respectively. No setup errors. All seven restored the working directory,
  environment and library digest. See `installer-variants-30b.log`. The
  probe initially compared a trailing slash from `abspath(".")` to
  `pwd()`, corrected before drawing conclusions.
- **Correct setup guidance** in `README.md`, `docs/src/installation.md`
  and the error text in `deps/build.jl`. Rust 1.85 cannot support
  the current let chains in `amalthea/src/ffi.rs`. The bundled Rust
  documentation identifies 1.88 as the stabilization point. The
  locked Criterion release requires 1.86. See `rustdoc-compat-30c.log`
  and `cargo-metadata-30c.json`. The local test compiler was 1.98.1.
  The lower language bound is not an execution result on 1.88.
  With no Cargo on the temporary path and downloads disabled,
  `installer-advice.jl` saw the original I/O exception and no
  output files before and after the text change. Compare
  `installer-advice-{prior,corrected}.log`.
- The package doctests and build passed again. The rendered installation
  page has the new advice and a main-branch edit link. See
  `docs-final30c.log` and the 27 pages in `docs-final30c-build/`.
  `serial-30c.log` confirms all 139 serial and scheduled IDs still agree.

### 2026-12-30 — Measured fixture dimensions

**Improve** the shape inventory, field and restart checks. A valid
nonzero length alone accepted a 1-element substitute for a 257-element
field. Equal products admitted a free-space transpose. Two backends
can repeat the same wrong shape. See `shape-control-old.log`.

- Correct the descriptive `workloads.toml` labels. The nine free-space
  workloads used to say `(Ny,Nx) = (8,6), (20,16), (40,32)`. Each
  actual array uses `(6,8), (16,20), (32,40)`. The general-mode fixture
  uses HE modes of order 2 and counts 2, 4 and 8. The former labels
  listed HE/TE/TM and 3, 6 and 9 modes. Keep each nominal Nt size class.
  The actual FFT length depends on the time window and spectral limits.
  Constructors, frozen arrays and numerical limits are unchanged.
- `validate_inventory.py` checks identities, shape products, transverse
  axes, the rFFT or complex FFT layout and oversampling. Use the measured
  dimensions for each fixture and size in `audit_checks.py`. Recheck
  field length on new and resumed gates. Require actual input and output
  shapes, time samples and spectral length on internal timing records.
  Keep public configurations and historical version 1 reports separate.
- Extend `FixtureChecks`, `FieldChecks`, `Checkpoints` and `RecordedEvidence`
  in `test/test_performance_audit.py`. Test realistic sizes and make
  the negative upstream pair differ only in its first value. Fifteen
  assertions caught the old acceptance rules (`shape-red.log`). The
  added reproduction test initially failed because the old command
  ignored its input (`shapes-red-observed.log`). The new check accepts
  reversed record order and rejects an aliased reference or an internally
  consistent grid belonging to another workload. All 16 methods passed
  under `python3 test/test_performance_audit.py -v` (`shape-green2.log`).
- Keep `describe_fixtures.jl` independent of the recorded values.
  Protect the frozen output, including a symlink alias. Check duplicate
  and unknown sizes, duplicate resume keys and missing identities.
  `shape-guards/guards.jl` passed 18/18 on a disposable copy
  (`shape-guards-2.log`). Initially including the script in Main
  shadowed the probe's saved bytes with a path string. Separate modules
  corrected the probe. The original file and copy stayed identical.
- Ran [the two-stage reconstruction](../../test/performance_audit/README.md#local-correctness-checks)
  with `--output "$o/measured-30.jsonl"`. Partial input was rejected.
  All 147 records matched with `--observed` and the resulting JSONL
  matched the frozen file byte for byte (`observed30.log`). Retained
  samples and binary fields passed for all 48 cubature runs, 16
  upstream-probe runs and three matrix runs (`dimensions-retained.py`,
  `dimensions-check30.log`).

### 2026-12-30 — Shared helpers and independent runners

The case rows describe the public test identities. The following
files also determine what those cases exercise. Their checks belong
to the caller and do not add top-level tests.

| Files | Decision and evidence |
|---|---|
| `test/native_gnlse.jl` | Share a fresh seeded input and a no-Raman control with identical linear operator and instantaneous coefficient. Require a Julia response without a native handle. Keep the measured shot noise in the silica case, disable it for the three sampled grids and verify increasing lengths. Continue from the observed first step and release each handle. See [Raman propagation](#2026-12-27--raman-propagation). |
| `test/cuda_spatial_setup.jl` | Share the radial and Cartesian setters. Check matrix, weight and window sizes before the foreign call and keep the handle live. Use explicit null or incorrect length only in the rejection cases. Verify retry behavior with valid arrays. See [spatial Kerr](#2026-12-27--cuda-spatial-kerr). |
| `test/cuda_spatial_raman.jl` | Keep a Julia FFT reference independent of both resident steppers. Separate the active radial columns from the zero columns, move the signal and check for leakage. Distinguish real and envelope options, mismatched response rejection and the 1, 49 and 50 line cases. Check the final retry at equal distance. See [device Raman](#2026-12-27--cuda-raman-propagation). |
| `test/performance_audit/run_sample.jl`, `run_upstream_sample.jl`, `run_sample_session.jl`, `run_upstream_sample_session.jl` | Retain fresh processes for independent probes and persistent sessions for isolated per-backend requests. Each launch selects the intended project, planning mode and one FFTW thread. Only a successful request warms its fixture, size and measurement. The two cores `run_sample_core.jl` and `run_upstream_sample_core.jl` keep separate stepper calls and emit fields in Julia order. The [retained sample check](#2026-12-30--measured-fixture-dimensions) covered 64 fresh and three persistent samples. |
| `test/python_performance/julia_worker.jl` and `python_worker.py` | Keep separate setup, solve and output observations. Reject stale backend identity, missing callback evidence, malformed stage counts and an output that cannot be read back. Inspect both full and feature-off fields. See [comparison safeguards](#2026-12-30--standalone-comparison-safeguards). |
| `test/standalone_wheels/collect.py` and `glibc228.py` | Keep aggregation independent of artifact production. Check every expected cell and report all failed ones. Validate architecture, library version, interpreter and bind paths before trusting the container command. The [tooling controls](#2026-12-26--validation-and-release-tooling) exercise malformed and substituted evidence locally. Container and release jobs were not dispatched. |
| `python-native/tools/offline_examples.py`, `installed_smoke.py` and `wheel_validation.py` | Keep the platform-specific isolation checks, the in-process checks of actual imports and the independent install from each wheel. A successful subprocess without proof of isolation, example coverage and installed paths is insufficient. See [offline examples](#2026-12-29--offline-examples-and-inventory-safeguards). |
| `python-native/tools/export_oracles.py`, `_validation.py` and `check_validation.py` | Keep source and fixture digests, revision, CoolProp version, exact family list and completion checks together. Clear subset selectors and disable accelerated numerical paths in the exporter. Verify the manifest independently in each consumer. A partial directory, even with completed earlier families, cannot qualify a wheel. See [the artifact controls](#2026-12-26--validation-and-release-tooling). |

### 2026-12-30 — Mixture example density

**Improve** `low_level_interface/mixtures/mixture_modeAvg.jl` and
the gas mixture case in `test/test_examples_smoke.jl`. In the original
full-length script the solver returned two rows of number density at
1,332 accepted positions. Passing that matrix to `Plotting.stats`
failed with shapes `(1332,)` and `(2, 1332)`. The first call to plot the
statistics prevented the later figures from running. See
`full-demos-a.log` at the mixture entry.

- The two components are both argon at 2.5 bar. `mixture_plot_data`
  adds the rows at each position in a copy of the statistics. Keep
  both original rows and the transform metadata. Use the statistics'
  distances, independent of the 201 saved fields.
- Check the distinct increasing positions, both raw partial densities
  against `PhysData.density(:Ar, 2.5)`, the plotted distances, transform
  classification and total, and the unchanged raw output after the call.
  An unequal 2 by 3 control must give `[4, 9, 16]`. This detects an
  axis swap or doubling the first component. Keep plotting optional
  for the scheduled checks.
- The `examples` bucket passed 173/173 with zero skips in 218.8 s
  (`examples-after.log`, `example-after-sets/`). The full script
  passed separately with PyPlot and the Agg backend in
  `full-demos-mixturefix.{log,json}` (35.91 s). That checks execution
  through the spectrogram. It does not judge the appearance of the plots.
  The plasma mixture selects Julia as expected. The fallback diagnostic
  printed over 1.3 MB in one line including scratch buffers. Keep
  [general plotting and diagnostic handling](BACKLOG.md#statistics-for-gas-mixtures)
  open separately.

### 2026-12-30 — Modal launch projection

**Improve** `diagnose_modal_cubature.py` and add
`FieldChecks.test_modal_projection_separates_gain_and_shared_spatial_error`
in `test/test_performance_audit.py`. A comparison between implementations
can miss the same missing column on both sides. Their agreement at
two modes also gave no assurance about four or eight.

- Both carrier launches excite the first mode only. An instantaneous
  cubic response makes all output columns proportional to that first
  spectrum. Use the [normalized radial overlap](../../test/performance_audit/README.md#modal-launch-projection)
  for each projected column. Compare each backend with its own
  reconstructed matrix. Retain both the first-mode and whole-field
  comparison across backends because overall gain cancels in the ratios.
- `modal-ratios.py` independently calculates the reference with
  SciPy adaptive integration and checks 64 and 128 Gauss–Legendre
  points. In `modal-ref.jl`, Julia QuadGK with independent roots and
  Bessel functions confirmed all 16 ratios within 2.84e-16 absolute.
  A column reversal gave relative error above 0.25 for all 48 outputs.
- Keep the two mode families as subtests. Use three complex samples
  per column. Doubling the entire field preserves the ratios with a
  unit relative gain error. Removing the second column on both sides
  gives zero pairwise error, but the independent errors must equal
  `abs(ratio) / hypot(1, ratio)`. Deleting it on one side also checks
  the backend labels. For four and eight modes, truncate after the first
  two columns. Require a projection error over 0.01 and a reduction to
  below 15% of that error after restoring the third. Its sign differs
  between the two families. Refuse a missing first mode and a transposed
  shape. The new method initially errored on both missing comparison
  calls. All 17 guard methods passed after implementation. See
  `projection-{red,green}.log` and the expanded
  `selectors30g/test_performance_audit.py.log`.
- Replayed all 24 pairs in `modal-cubature-29/`. The first spectra
  agree to 1.84e-15 relative. At two modes the two implementations
  agree with the reference within 8.82e-9 even at the loosest budget.
  For four and eight modes the Julia projections meet that bound.
  The Rust errors range from 3.43e-6 to 4.37e-4. The disagreement
  starts at mode 3, the first zero beyond 8 in each Bessel family.
- `modal-cc.py` first identified matching Clenshaw–Curtis orders.
  `modal-predicted.py` then selected the orders independently by
  doubling the intervals and applying the requested L2 convergence
  limit and evaluation budget. Accurate Bessel values predict the Julia
  ratios within 9.80e-16 relative. Using the two-term formula at
  arguments of 8 and above predicts Rust within 3.43e-15. The two
  lowest coefficients in those larger cases agree with the independent
  integral within 6.67e-16 absolute. See `verify-proj.log`.
  Keep the pointwise approximation check `jn_matches_j0_j1` and
  the small-grid Julia modal tests for their own coverage. Their
  results cannot establish large-mode agreement. See the
  [product follow-up](BACKLOG.md#higher-radial-mode-accuracy).
  This isolates the initial scalar and general-order projections.
  It does not attribute every larger-grid solve difference to J₀ or J₁.

### 2026-12-30 — Tooling isolation and dependency validation

- **Improve setup** for `test/test_{benchmark_guard,glibc228_release,glibc228_validation,parallel_group_tests,python_native_validation,release,validate,verify_release_assets,wheel_collection}.py`.
  Import each sibling and any CLI modules that change the search path
  inside a scoped replacement of `sys.path`. Keep paths available for
  direct execution even with `-I`. Both import orders had seven leaks.
  The first import of the release helper determined which test
  exposed one of them. See `tool-import-before{,-reverse}.log`.
  Both orders now show zero in `paths-tooling-30h-*.log`.
  Reversed modules and methods passed without changing directory,
  environment or import path (`tooling-reverse-30h.log`).
- **Improve** `DurablePreparationTests.test_dependency_resolution_uses_selected_exact_patch`.
  Running the original version on system CPython 3.12.3 failed at import
  because the host had `packaging` but lacked pip
  (`py312/test_glibc228_release.py.log`). The preparation helper
  `test/standalone_wheels/glibc228_release.py` uses the public package
  when present. Keep the bundled fallback for other interpreters.
  The former mock stopped at command construction. Now complete an
  offline selection for 3.14.8 with one native wheel, the HDF5 extra,
  pytest and a conditional child. Verify the selected patch, ABI,
  manylinux tag, ELF versions up to 2.28, normalized identity, active
  requirements and exact output files. Retain an inactive Windows
  marker to detect use of the wrong environment.
- **Add** `test_dependency_rejection_leaves_no_verified_provenance`.
  Mutate one property at a time. Require rejection for a foreign tag,
  newer Python requirement, glibc 2.29, absent or outdated child,
  wrong digest or size, duplicate distribution, mismatched name or
  version, missing version and repeated name. The last five used to
  pass (`closure-red.log`). Check the expected error and absence of
  verified provenance for every case. Compare name and version
  headers to the normalized candidate before recording the dependency.
  All 18 preparation methods passed on four interpreters
  (`closure-3*.log`). No real index or installation was used.
- **Verify selection** with `python -I test/test_NAME.py -v`. All 141
  methods in the 11 modules independent of NumPy passed on CPython
  3.12.3, 3.12.12 and 3.13.11. The latter two have only pip's bundled
  copy. All 154 methods including the 13 comparison methods passed on
  3.14.5 (`imports-30h.log`, `isolated-*-30h/`). Unittest and pytest
  passed the same 154 methods with 671 subtests (`tooling-final.json`,
  `collect-tooling-30h.log`, `pytest-tools-30h.xml`). The nine direct
  workflow selectors ran 113 methods. The combined job ran the other
  41 plus 53 Julia-backed Python cases with integration required
  (`selectors30h/`, `wrapper-ci-30h.xml`, 94 passed, 84 subtests).
  See [tooling commands](native-port/TESTING.md#5-commands).
- **Keep separate** the three `test*` functions outside test modules.
  `wheel_validation.test` and `glibc228.test` are CLI operations and
  `parallel_group_tests.test_roots` enumerates source directories.
  Neither discovery nor the review register counts them as test
  methods. Parsed 131 Python files at the respective 3.9 or 3.11
  grammar floors, 13 TOML files, six workflows and Dependabot
  configuration. The stable Linux matrix contained all eight
  groups with the expected worker counts (`surface-30h.log`).

### 2026-12-30 — Numerical admission by workload and size

**Keep all 147 comparisons**, including exclusions. See
[the per-size register](test-audit/fixtures.tsv). `Admit` applies only
to that size, CPU comparison and inputs. `Exclude` records a measured
failure. `Unsupported` means the independent reference never produced
a comparable field. Keep these distinctions when selecting any timing
sample. Do not infer eligibility from a historical row of the same name.

- Ran `python3 test/performance_audit/run_correctness.py --size SIZE --timeout 2400 --output FILE`
  for each size, with `--workers 1` on the largest. See
  `fixture-29-{small,medium,large}.json`. The large run used `--resume`
  after interruptions. Rechecked all 23 earlier successes from
  `fixture-29-large.pre-resume.json` and all 31 from
  `fixture-29-large.pre-resume-30c.json` against the final report.
  All retained values were identical. The completed gate returned 1.
  The final records contain no missing, duplicate or timed-out cases.
- Rechecked the field length against the [measured dimensions](#2026-12-30--measured-fixture-dimensions).
  Read emitted values even on nonzero exit. Recompute both step and
  solve decisions, the maximum of accepted and requested errors and
  the two feature separations. `effect` compares the disabled feature
  with Julia and `separation` compares it with Rust. Both must exceed
  `effect_floor`. The field error must be below the smaller of 1e-6
  and one quarter of the Julia effect. For 21 accepted rows the
  second bound was tighter. The maximum passing step error was 49.93%
  of its limit. The maximum passing solve error was 83.35% of its
  limit. Both separations reached at least 2.36 times the floor.
  See `refresh-final.log`, `dimensions-final.log` and `audit-eligibility.log`.

| Size | Admit | Exclude | Unsupported |
|---|---:|---:|---:|
| Small | 43 | 4 | 2 |
| Medium | 33 | 14 | 2 |
| Large | 33 | 14 | 2 |
| All | 109 | 32 | 6 |

**Evidence for every exclusion**

| Workloads | Decision and control |
|---|---|
| `modeavg_env_{ppt,adk}`, three sizes | Six unsupported references. The manually constructed Julia `PlasmaCumtrapz` receives complex fields and raises `InexactError`. Do not substitute the Rust result or an absent plasma response. Keep the real-grid controls. |
| `modeavg_real_zdependent`, three sizes | First step 5.26–5.27e-9 vs 1e-9. Both final checks pass. Reducing the 10 mm step by a factor of ten gives 4.90–4.91e-10 and a requested-distance error below 2.68e-7. Keep the original step. |
| `modeavg_env_raman_sdo`, three sizes | Step 2.51e-6, accepted 1.50e-5 and requested 1.25e-5 vs 1e-6. A tenth of the propagation step improves the first result but leaves the requested error essentially unchanged. Keep the original coarse check and the [resolution test](#2026-12-29--envelope-resolution). |
| `free_real_zdependent` and `modal_real_tapered`, three sizes | Requested errors near 3.33e-4 and 4.40e-4 despite accepted errors below 1.40e-10 and 5.07e-8 respectively. Tapered medium and large also miss the 1e-9 step limit. Retain [both endpoint checks](#2026-12-27--variable-spatial-dense-output). |
| Other non-Raman modal rows, medium and large | Ten per size. Step errors from 2.20e-10 to 1.51e-7 exceed 1e-10 although both solve errors remain under 2.34e-7. Keep all mode, polarization, mixture and wrapper variants. See the [scalar and general-order controls](#2026-12-30--modal-launch-projection). |

The step refinement used `fixture-refine.jl` and its log. In
`fixture-sdo.jl` and `fixture-sdo.log` the small SDO case retained 512
frequency samples. Fourfold temporal oversampling reduced the first
and requested errors to 1.56e-7 and 7.78e-7, respectively. At 32-fold
oversampling the errors were 2.44e-9 and 1.22e-8. The effect stayed
above 6.90e-4. These diagnostics leave the workload unchanged.

**Historical and platform checks.** All 41 tracked files under
`test/performance_audit/results/` matched HEAD byte for byte. Keep
the [19 accepted historical matrices and 12 rejections](#2026-12-30--performance-fixture-safeguards)
separate from this run. Repeated the portable and host-native diagnostic
with one sample on Linux (`apple-linux-30e.json`). Both Linux reports
passed scan cleanup, exact modal results and the 12 field comparisons
per report. Both were correctly refused as Apple Silicon evidence
(`audit-eligibility.py`). No new speed claim.

### 2026-12-30 — Scope and local source identity

**Keep the incoming work.** The initial patch touched 40 tracked
files and the audit log already existed outside the index. Compare
with that starting tree when attributing a change. `compare-local.py`
applied the saved diff in an evidence directory and checked the old
and new blob hashes. Seventeen files still matched the initial local
versions exactly and 23 have additional edits. See
`compare-local-30i.log`. There was no revision switch.

**Separate solver changes from tests.** Compared 107 source and
build inputs in `src`, `ext`, `amalthea/src`, both Python libraries,
the Rust extension, both Cargo manifests and the shared build script.
Twelve of the starting versions in this set came from the local patch.

- 83 files matched byte for byte. In six Julia modules the parsed
  expressions matched after removing source locations and masking
  documentation strings. See the [doctests](#2026-12-29--executable-module-documentation).
- Three files are dedicated Rust test modules reached only through
  `#[cfg(test)]`. Compared syntax trees for 15 other Rust files
  with `syn` 2.0.118. Exclude test items, fields and statements,
  evaluate the non-test alternative and disregard documentation
  attributes. The sole remaining change bound the integer result
  of the same `cufftDestroy(self.free_fft_c2c)` call to `_status`.
  Only the [teardown test](#2026-12-27--rust-device-tests) observes
  it. The expressions matched after accounting for that binding.
- Negative controls distinguished different calls in Rust and different
  multipliers in Julia. Early comparison attempts failed to normalize
  macro locations, test-only initializers and the previously guarded
  production alternative. The final comparison in `source-check/check4.log`
  checks the one status binding explicitly. This is a source comparison.
  The execution checks still determine actual backend and behavior.

**Local runner copies.** `recheck-inputs.py` checked three 395-file
receipts. The stable Linux workflow and serial replay used identical
Julia sources, tests, data, project, manifest, workflow, scheduler
and checkout CPU library. The 1.11.9 probe resolved its own offline
manifest. The saved initial and resolved files are separate. Differences
since staging were limited to independent Python tooling, its tests
and the performance README. Reran those tests in the live tree.
See `staged-inputs.log`, `workflow-{final3,serial2,jl111}.sha256`
and [tooling verification](#2026-12-30--tooling-isolation-and-dependency-validation).

### 2026-12-30 — Rendered manual links

**Improve** the index and two section links. The documentation build
and doctests passed before the correction. A separate check of the
actual HTML found four broken destinations in `rendered-final30i.log`.

- `docs/src/index.md` pointed to the simple interface and the numerical
  model as if both headings were on the home page. Use their source
  page paths. Follow the links into the generated site.
- `docs/src/scans.md` and `docs/src/model/modal_decompositions.md` used
  lowercase fragment identifiers. The rendered IDs preserve case.
  Use named section references for Execution over SSH and Multi-mode
  guided so Documenter also resolves them at build time.
- `docs-final30j.log` passed the doctests and local build.
  `python3 "$o/rendered-links.py" docs-final30j` verified 1,825 local
  link and asset references across all 27 HTML pages with 763 distinct
  page and identifier pairs. All four former failures now resolve.
  Checked one reference per page to each of the two deployment scripts
  separately. The build stops before deployment. No external URLs
  were requested. See `rendered-final30j.log`.

### 2026-12-30 — Modal projection repeatability

**Keep** the three independent comparisons in
[the launch check](#2026-12-30--modal-launch-projection). Repeated
`python3 test/performance_audit/diagnose_modal_cubature.py --output FILE`
in the separate CPU copy `workflow-final3`. In `modal-final30.json`,
all 24 fixture, size and budget identities matched the earlier run.
Each recomputed error agreed to within 1e-13 absolute
(`verify-proj.py fresh`, `verify-proj-fresh.log`).

- Compared the raw frequency-by-mode matrices as complex values from
  the two runs. All 32 small and medium fields were byte-identical.
  For the 16 large fields the maximum change in relative norm was
  3.24e-16 for Julia and 3.28e-16 for Rust. Peak absolute change
  divided by peak magnitude stayed below 4.43e-16. See
  `modal-raw-fields.log` and `modal-raw-diffs.log`.
- The maximum first-mode error between implementations was 1.82e-15.
  Whole-field and Rust projection errors still reached 4.37e-4.
  Julia projection errors stayed below 8.82e-9. These figures
  measure different quantities. The first mode cannot stand in
  for the projection of all modes.
- `modal-mutations.py` exercised the actual `FieldChecks` method with
  nine changes, one at a time. Comparing only the first column, reusing
  Julia's result for Rust, changing storage order, zeroing higher
  modes, dropping signs, ignoring gain, substituting the whole field
  for the first mode, losing phase and dropping the third of eight
  modes each triggered assertions. No mutation depended on an exception
  or skip. Both the initial and restored functions passed
  (`modal-mutations.log`). Keep [the product finding](BACKLOG.md#higher-radial-mode-accuracy)
  open independently of this diagnostic.

### 2026-12-30 — Linux physics on two Julia versions

**Keep** the additional physics selection. Ran
`python3 test/parallel_group_tests.py --group physics --max-workers 2 --ci`
with installed Julia 1.11.9 on the isolated CPU checkout. Used an
offline package resolution with the same project, separate manifest
and estimate planning. See `jl111-start.log`, `jl111/` and
[the input checks](#2026-12-30--scope-and-local-source-identity).

- Both workers passed (1,882 and 1,318 assertions). Matched all 14
  identities and all 412 item and nested set paths, multiplicities and
  direct pass counts against Julia 1.12.6. No skips or broken assertions.
  `check-111.py` verifies both worker commands, assigned items, source
  directory, environment overrides, summaries and coverage files.
- LCOV identified 39 local files. It omitted `test/test_simplefibre.jl`.
  The actual test report contains eight constructor and six method
  assertions from that file on both versions. Keep the execution
  reports as the primary inventory. See `check-111.log`.
- Cold preparation in `jl111/worker_preflight.log` and
  `workflow-30/worker_preflight.log` emitted nine `Vararg` deprecations
  on each version. `vararg-source.jl` extracted the seven tuple
  expressions and evaluated them one at a time with
  `--check-bounds=yes --depwarn=yes`. The first attempt buffered
  output together. Capturing each expression separately gave five
  warnings in `src/Amalthea.jl`, one in `src/Modes.jl` and three
  in `src/Capillary.jl` on each version. See `vararg-{111,112}.log`.
  Keep those warnings visible. Runtime method dispatch is a
  [separate compatibility task](BACKLOG.md#julia-vararg-deprecations).

### 2026-12-30 — Drawing the full examples

**Improve** `ExampleRunner.run_script` in
`examples/low_level_interface/run_all.jl`. A valid exit from the
script does not rule out an error deferred until drawing. In
`demo-render.jl` a real Agg figure contains an invalid math label.
A second script records a draw event after writing a valid label.
A third script has no plotting dependency.

- The previous runner succeeded on all three, but the event was never
  recorded (`demo-render-before.log`). The new runner asks the loaded
  extension to draw every open figure after the script returns. It
  detected the bad label and reported just that file, drew the second
  figure, and ran the third without loading the extension. The control
  verified four assertions including the two completion markers
  (`demo-render-after.log`). No GUI dependency was added to the
  ordinary [examples group](native-port/TESTING.md#full-julia-demonstrations).
- The original free-space batch completed four scripts. The fifth,
  `examples/low_level_interface/freespace/radial_hcf.jl`, propagated
  successfully but called `Plotting.cmap_white` with three positional
  arguments. The extension accepts one positional argument and
  keywords `N` and `n` (`full-demos-free.log`). Keep the requested 512
  entries and ten control points. Use the actual 15 μm domain for
  both the radial and mirrored plots. The old axes reached 4 mm and
  ±1.8 mm. There is no change to propagation or field reconstruction.
- **Improve** `radial.jl`, `radial_env.jl` and `radial_hcf.jl`.
  Select the nearest grid point to zero instead of the preceding
  sample. Use increasing log limits from −6 to 0. Derive the radial
  bound from the domain. Preserve the 1.8 mm central view in the two
  4 mm examples.
- `inspect-radial.jl` used asymmetric arrays and drew the actual
  plotting sections under Agg. Both original 4 mm scripts used row
  two of four for zero time and reported −6.6 as the lower limit
  (`inspect-before-radial{,_env}.log`). The hollow-core script
  reproduced the method error (`inspect-before-radial_hcf.log`).
  All three corrected sections passed 26 checks each. These cover
  the four radius or frequency panels, time slice, axis extents,
  three mirrored fields, colour counts and endpoints. See
  `inspect-radial-1.log`. The complete reruns are recorded separately
  in the [example register](test-audit/examples.tsv).

### 2026-12-30 — Colormap signature and manual

**Improve** the `Plotting.cmap_white` docstring in `src/Plotting.jl`.
The extension in `ext/AmaltheaPyPlotExt.jl` takes a name and two
keyword counts. An omitted `N` selects 4,096 interpolated points. The
old signature advertised a positional 512. The documentation now
shows both defaults and the hollow-core example's ten control points
and 512 interpolated points.

- `plotcheck.jl` on the current `workflow-render` copy under Agg
  reproduced rejection of three positional arguments and compared
  the default to eight and ten control points. The trial with
  `N=n=10` failed one of eight checks. PyPlot's matrix constructor
  uses at least 256 colour table entries. Interior samples then
  fall between the control points even for equal counts.
- `plotcheck-aligned.jl` passed 17 checks. For ten and eight controls
  use 262 and 288 samples so both endpoints and each interior control
  line up with the lookup grid. Compare every channel to the original
  palette with its first colour replaced by white. Independently
  compare the smaller case to a 256-entry PyPlot table built from
  the ten modified controls. Both checks require maximum absolute
  error below `5e-14`. The original unaligned comparison differs by
  more than `0.01`. See the corresponding `.log` files.
- Ran Julia 1.12.6 with `--startup-file=no --project=docs` through
  the render portion of `docs/make.jl` and verified the loaded source
  and restored FFTW planning. The package doctest passed. Checked
  1,825 local targets and assets across 27 pages with 763 identifiers
  and no broken links. The 54 deployment script references remain
  outside this local run. Although Documenter warned about remote
  branch discovery during doctests, all 27 generated edit URLs use
  `main` and point to existing manual files. Verified both signatures
  in the rendered module page. See `docs-final30k.log`,
  `rendered-final30k.log` and `rendered-final30k-edit-links.log`.
- `source-check/check5.log` confirms unchanged Julia expressions
  outside documentation in all seven edited modules. The standalone
  reference inventory still hashes docstrings. Precisely one of 92
  source hashes changed. The validator correctly refused
  `oracles-final30c` after the edit (`refused-before-doc.log`).
  Preserve the stale evidence and regenerate the entire inventory
  before qualifying either wheel.

### 2026-12-30 — NumPy after radial setup

**Track separately.** The full `radial.jl` and `radial_env.jl` runs
in `full-demos-render-space.log` reached the canvas, then failed to
invert a Matplotlib transform. The smaller plot check imported PyPlot
before constructing the panels. It had never run the native radial
setup in the same process.

- In three fresh Julia 1.12.6 processes, `qdht-order.jl` calls
  `NonlinearRHS._init_rust_qdht_blas()` and imports PyPlot in
  opposite orders. Use the matrix with rows (2, 1) and (1, 3), whose
  determinant is 5. The expected inverse has diagonal (0.6, 0.4)
  and both off-diagonal entries −0.2. Require the same inverse in
  Julia before and after initialization and in NumPy. Draw a real
  Agg mesh and colour bar.
- Julia's OpenBLAS uses the 64-bit integer interface. The PyCall
  environment here uses NumPy 2.4.6. With default BLAS policy and
  PyPlot loaded last, Julia still passed. NumPy's inverse and the
  canvas both raised `LinAlgError` with missing `dcopy_` and
  `dgesv_` bindings. See `qdht-late.log` (five passes, two errors).
- Loading PyPlot first passed 7/7 with the native policy unchanged.
  Loading it last with `AMALTHEA_QDHT_BLAS=off` also passed 7/7.
  See `qdht-early.log` and `qdht-off.log`. The latter isolates
  initialization and is excluded from the full example checks. The
  [native binding](BACKLOG.md#numpy-and-the-qdht-blas-library)
  needs a separate fix. A working example import order alone cannot
  guarantee arbitrary consumers can import NumPy later.

### 2026-12-30 — Queue worker participation

**Improve** `test/test_queueexec_concurrency.jl`,
`test/test_scans.jl` and their shared helper
`test/queue_participants.jl`. The earlier checks on task counts
and worker settings allowed one process to claim every point in a
two-worker scan. Reducing the requested count to one in each of
three scans passed all 16 assertions in `queue-one-before.log`.

- Keep the separate attempt and completion records, failed third point,
  independent triggers, field, step endpoint, queue state and worker
  teardown. Run the two simultaneous scans with one and two threads
  per worker. Compare the Julia, FFTW and package settings inside
  every callback against the requested count.
- Hold the first claim on each process while the other workers
  acquire theirs. Give each scan a private marker directory. Check
  distinct process IDs in the parent, excluding the parent itself.
  Exercise both manual two-worker scans, the two four-worker launches
  in the same session, both concurrent resident scans and their
  failure case. Check that the expected queue path exists inside the
  callbacks and that the queue and pidlock disappear afterward.
- The first candidate with the process checks passed 2,469
  assertions across both test items (`queue-candidate.log`). In
  a 16-point run one process claimed two tasks and the other 14.
  Require each process to work and the full set of indices exactly
  once. Leave the division of work to the scheduler.
- With a single process per scan the new check failed six assertions
  across three scans. It detected three absent participants and
  three incomplete result sets after the bounded waits. For this
  fault alone the isolated copy uses a one-second wait in place
  of 180 seconds. See `queue-fault-one.{patch,log}`. With both
  processes present but the thread count forced to one, both
  record comparisons for the second scan failed. The observed tuple
  ended in 1, 1, 1 where 2, 2, 2 was required
  (`queue-fault-threads.{patch,log}`).
- `queue-proof.jl` tests the shared helper with a missing live queue,
  no worker, the parent process, a separate Julia process, leftover
  queue and lock, and full cleanup. It captures each expected
  failing assertion in a private test set. All 12 controls passed
  (`queue-proof.log`). The callback runs in the worker's `Main`,
  so the parent sends the wait expression with the callback. Each
  process can load the package without importing a test module.

These checks used isolated CPU copies, the checkout release library,
Julia 1.12.6, `LUNA_BUCKET_TAG=io`, the selected files in
`LUNA_BUCKET_ITEMS` and `julia --startup-file=no --project test/run_group_bucket.jl`.
The [register](test-audit/julia.tsv) counts the final assertions,
including the additional queue and lock checks.

### 2026-12-30 — Rectangular modal slices

**Improve** `examples/low_level_interface/rectangular/rectangular_modal.jl`.
The full initial run in `full-demos-c.log` finished propagating 18
modes. The first time slice then indexed a sixth dashed line style
in a vector of five. That stopped the script before either spectral
comparison. The requested 5, 9 and 9.8 cm distances all selected the
final plane of a 1.5 cm guide.

- Keep all 18 modes, the full spatial setup, 201 saves, statistics,
  both two-dimensional plots per mode and both summed comparisons.
  For the one-dimensional plots show the three orders of the second
  index together at each fixed first index. Use the same two interior
  planes at one and two thirds of the length. Preserve the 150–300 nm
  passband. The general [plotting limitation](BACKLOG.md#plotting-more-than-five-modes)
  remains separate.
- `rect-check.jl` uses the original mode definitions and a real grid,
  with seven planes, independently weighted modes and a third harmonic
  in the bandpass. Both original selector pairs chose indices 7 and
  7. Calling the time and spectrum functions separately reproduced
  the bounds error at index 6 in the exact style table in both.
  All ten controls passed.
- The actual revised plotting section selected indices 3 and 5
  on this grid. The check drew all 14 one-dimensional figures.
  It matched all 76 curves to their mode, position, axis, legend,
  two line colours and three individual style patterns. Compared
  the ratios of peak values with squared mode amplitudes, including
  the summed powers, to a relative bound of `1e-12`. All 327
  checks passed (`rect-check-1.log`). Keep the warning about more
  than 20 open figures in the full example visible. This example
  deliberately plots every mode.

### 2026-12-30 — Distance selections in examples

**Improve** `examples/low_level_interface/stepindex/step_modeAvg_env.jl`.
A successful full run had plotted the final spectrum twice. Replace
the 0, 2.5 and 5 m request with the entrance, midpoint and exit
of this 2 m fibre. Use the same range for the optional time plot.
Correct the inactive plot instructions in
`stepindex/stepscg_modeAvg{,_env}.jl` and
`gnlse/simplescg_modeAvg_env.jl`. Their Julia expressions are unchanged.

- The original and revised plot calls used the same actual output
  (`step-planes.jl`). The old indices were 1, 201, 201 with identical
  data and labels for the last two curves. The new selections are
  1, 101 and 201. Verified wavelengths, labelled positions and
  every spectral value against the corresponding column of the full
  spectrum. Normalized peak differences between pairs were 0.9563,
  0.9566 and 0.5709 against a floor of `1e-4`. All 31 checks passed
  in `step-planes-1.log`. The full fresh-process run including drawing
  also passed (`full-demos-render-stepplanes.{json,log}`).
- **Keep** the other active position requests.
  `plot-args.jl` walked the parsed examples for
  `Plotting.time_1D`, `spec_1D`, `spectrogram` and
  `Processing.getEt`, `getEω` and `getIω`. Of 63 calls with
  extra positional arguments, three select a spectral axis only.
  `example-positions.py` checked all 172 distance arguments at
  60 call sites across 27 files with the declared lengths and 201
  output samples. The four rectangular selections and one step-index
  call were the only out-of-range or repeated-plane selections.
  All five are corrected. `nearest-planes.jl` compared independent
  nearest indices with Julia's `Processing.nearest_z` for both
  versions, passing 61/61 each. See `example-positions.log`,
  `nearest-planes.log` and `workflow-{render,latest}-positions.json`.

### 2026-12-30 — Optional library and required preflight

**Improve** `test/test_interface.jl` (Interface non-Marcatili modes)
and `test/test_queueexec_concurrency.jl`. Direct Julia tests also run
in a checkout without a compiled release library. Keep the native
requirement in `test/validate.py`.

- The three original mode checks rejected valid Julia fallbacks. All
  three propagations ran. Ten assertions passed and the three
  `RustNativeStepper` checks failed. Use `observed_solve` to request
  native execution with the legacy stepper disabled and to check the
  reported configuration and actual type on each call. Require
  `RustNativeStepper` when the library exists and `PreconStepper`
  otherwise. Restore both observation and warning state. Keep shape,
  finiteness, field evolution and the separate vector-field rejection.
  All 19 fallback checks passed with one explicit resident-only skip.
- The old queue fixture tried to construct native handles on all
  23 non-failing points. Every load failed and three completion
  assertions failed with 13 passes. Gate only the native handle
  and step. Keep both simultaneous queues, the injected failure,
  process and thread counts, all attempts and completions, and
  cleanup. This passed 25 checks with one explicit native-only skip.
- Ran `julia --startup-file=no --project test/run_group_bucket.jl`
  on each affected item with `AMALTHEA_RUST_SKIP_DOWNLOAD=1` in
  `workflow-nolib`. The release file was absent before and after.
  See `nolib-{before,after}-{sim_interface,io}.{log,rc}` and the
  matching set reports. The strict preflight from `validate.preflight_code()`
  exited 1 with `ENOENT` for that exact path in
  `no-library-preflight.log`. This prevents interpreting a successful
  developer fallback as native validation.

**Keep** the independent four-worker check in `test/test_scans.jl`.
An isolated substitution of one worker for four in both repetitions,
with a one-second wait only in that probe, failed all six intended
checks. Each run missed participants, a numbered HDF5 output and a
completion marker. The remaining 2,447 assertions passed with no
errors or broken tests (`queue-fault-exec.{patch,log}`).

### 2026-12-30 — Radial example axes and rendering

**Improve** `examples/low_level_interface/freespace/radial.jl`,
`radial_env.jl` and `radial_hcf.jl`. Load PyPlot before QDHT setup,
keep the original native BLAS policy, and label the coordinates
actually passed to each panel. The distance grid uses centimetres,
the radius uses millimetres, and each mirrored plot shows time in
femtoseconds and radius in millimetres. Mark the two normalized
comparisons as intensity. Keep the [binding defect](#2026-12-30--numpy-after-radial-setup)
open separately.

- `axis-check.jl` evaluates the plot sections with asymmetric
  inputs, a time grid whose central index differs from zero time,
  and a known colour range. It draws every panel, reconstructs the
  coordinates from mesh edges, and checks the selected arrays,
  limits, labels, energy curve and normalization. The original hollow
  core panels missed six labels. Each of the other two scripts
  failed 15 assertions. See `axis-check-before.log` and
  `axis-before-{radial,radial_env}.log`.
- The revised sections passed 65, 72 and 72 assertions respectively
  in `axis-check-candidate.log`. With `MPLBACKEND=Agg` and
  `AMALTHEA_NATIVE_GPU=off`, the regular example runner completed
  all three original-length simulations and drew their figures in
  fresh Julia processes. See `full-demos-render-radial.{json,log}`
  (exit 0, 1,661 s, including precompilation).
- `demo-source.jl` checked every script, the runner and four CSV
  inputs against the copies used for full validation. Of 58 inputs,
  50 match exactly and three changed a single comment each. Five
  scripts have changed executable code and require distinct reruns.
  The checker compared Julia expressions including source locations
  and detected an injected extra call in each file. All 187 checks
  passed in `demo-source-candidate.log`.

### 2026-12-30 — Native rejection and observer controls

**Improve** `check_ineligible` in `test/backend_controls.jl`.
The two assertions previously passed if a constructor returned a
`NativeIneligible` object as an ordinary value. The fallback requires
the exception to be thrown. Discard a normal return before checking
the captured exception and its reason. Keep the specific message
checks in the density, eligibility, Kerr, stepper norm, vector,
envelope, taper and four mixture items. A different rejection must
still fail.

- `dispatch-proof.jl` captures the helper's assertions in a private
  Julia test set. Before the change, a returned error with the
  expected message gave two passes and zero failures. The probe
  required zero passes and one failure. The other four controls
  passed (`dispatch-proof-before.log`).
- The corrected helper passed all five controls including normal
  return, returned exception, correct and wrong rejection reasons
  and identity of a propagated unrelated exception. The existing
  plasma shape and preionisation checks already ignore normal
  return values. **Keep** both.
- **Keep** `observed_solve`. A stale prior stepper, an unexpected
  fallback and two changed configuration flags triggered the
  intended one, one and two failures. The correct report passed
  all three checks. The inherited flags, logger and both references
  were restored on every path, including a deliberately interrupted
  solve. All 20 checks passed. See `dispatch-proof-candidate.log`
  from `julia --startup-file=no --project dispatch-proof.jl PATH_TO_HELPER`
  in the evidence tree. These are injected state controls. The
  actual constructors and public solves remain in their Julia items.

### 2026-12-30 — Named Julia test imports

**Remove unused names** in five items. The first, polarisation
item in `test_interface.jl`, the ionisation item and
`test_stepper_rust.jl` no longer use `@test_throws`.
The native density and general eligibility guards use
`RustNativeStepper` directly. Only their shared helper refers to
`RK45.NativeIneligible`. Drop the two redundant type imports.
Keep the other item-specific imports in the same source files.

**Keep** both imports of `hcubature`. The capillary item uses
`Amalthea.Modes.hcubature` from HCubature.jl. The rectangular item
uses Cubature.jl. Both pass the binding to `mode_normalisation.jl`
by including it in their own module. The call there integrates raw
fields and needs each item's original backend.

`test-imports.jl` inspected the parsed named imports in each Julia
item or standalone file under `test/` and `amalthea/tests/`. It
reported seven candidates among 330 names and only the two shared
bindings among 325 names after cleanup. See
`test-imports-{before,after}.log`. In `imports-only.jl` the five
files differed at first and matched exactly after masking only
import and using declarations. The same comparison detected an
inserted call in each file and the real rejection-helper change.
All 16 controls passed (`imports-only.log`). No case or assertion
was removed.

### 2026-12-30 — CPU repeat and final test inputs

**Keep** the full eight-group run and the separate worker reports.
A repeat on the same CPU build matched the original group runs
at every item, nested path, occurrence and direct assertion count.
Both used `python3 test/validate.py --all --max-workers 3` with a
local FFTW library, offline Cargo and empty `RUSTFLAGS`. Evidence
under `.rust_test_logs/test-audit-20261226/` includes

- `complete-cpu-2/20261230T115324Z-tltvucwo`
- `complete-cpu-3/20261230T123934Z-bzfeoxsa`
- `gatecheck-preinstall.log` and the two corresponding `-sets` trees.

Both runs verified the local release library, the 111 directly
selected Cargo tests plus queue child, eight strict HDF5 checks,
and 21 Julia workers. All 139 items and their 2,714 nested sets
agreed. Each run had 15,326 passing assertions, 43 device skips,
one unavailable thread configuration and no broken assertions.
A separate local `--ci` run on `workflow-render` agreed on all
66 item and nested records of the example group, with 173/173
assertions (`workflow-30j`). These are checks **before** the latest
queue, dispatch and plot changes.

**Improve** the comparison of evidence from separate runs. The
two runs above finished before the first candidate was copied into
the checkout. The first installer compared 395 input hashes, copied
12 inputs including one new file, and checked all 396. The next
comparison covered the rejection helper and five import changes,
including a second edit to `test_interface.jl`. In total 17 files
differ from the preceding set. The 396 hashes include the workflow,
source, library, build inputs, tests, examples and Julia manifests.
The final checkout and isolated serial copy match. The library-free
copy differs only by omission of the release library.
See `stage-proof-{before,checkout}.log`, `guard-inputs.sha256`,
`ready-changes.sha256`, `checkout-ready.sha256` and
`absent-ready.sha256`. This comparison does not cover documentation.

Replayed the [187 example input checks](#2026-12-30--radial-example-axes-and-rendering)
and [25 guard and cleanup controls](#2026-12-30--native-rejection-and-observer-controls)
in the working checkout. Both passed (`demo-source-checkout.log`,
`dispatch-proof-checkout.log`). `definitions-ready.log` also found
the new shared queue helper without adding a discovered item.

### 2026-12-30 — Complete Julia reference export

**Keep** separate reference generation for the installed Python
package. Use `python-native/tools/export_oracles.py` with all
developer selectors removed and the native and legacy Rust switches
disabled. The checkout package and the export scripts must match the
manifest even when a documentation change leaves the data unchanged.
The following `python-native/tools/` generators supply the trajectory,
limit and callback checks in the [Python register](test-audit/python.tsv).

| Exporter | Coverage preserved |
|---|---|
| `export_capillary_oracle.jl` | Seven envelope cases. Retain launch, dispersion, nonlinear input, fixed and adaptive output, reduced, loss-off, Kerr-off, HE12, fine time spacing and N₂. |
| `export_real_capillary_oracle.jl` | Eight carrier cases. The no-THG and fourth-order controls distinguish this path from the envelope comparison. |
| `export_plasma_capillary_oracle.jl` | Eight cases. Separate ADK and PPT, no plasma, preionisation, no Kerr, no THG, refinement and fourth order. |
| `export_raman_capillary_oracle.jl` | Keep all 24 cases and the independent Julia FFT response. Separate species, grids, vibration, rotation and response-off controls. |
| `export_profile_capillary_oracle.jl` | 44 profile directories with position-dependent radius, gas density, linear operator and response comparisons. |
| `export_profile_limits_oracle.jl` | Keep the 12 additional files in the same family. Check attenuation limits at constant and callable radius and zero density on both grids. |
| `export_mixture_capillary_oracle.jl` | Keep 41 cases, including removed-species, single and split gas, loss, response and order controls. The species and density profiles must stay paired. |
| `export_modal_capillary_oracle.jl` | Keep 45 modal cases. Point values and fixed-node output isolate the kernel from differences in spatial integration. Include vector, plasma, polarisation and linear controls. |
| `export_callback_oracle.jl` | Six Cartesian fixtures cross the two grids with constant, varying and linear variants. Retain exact field and density data, fixed-node and adaptive checks. |

Ran `python3 python-native/tools/export_oracles.py --output "$o/oracles-final30d"`
and `python3 python-native/tools/check_validation.py oracles "$o/oracles-final30d"`.
All 21 exporter commands succeeded for 20 families using Julia 1.12.6
and CoolProp 7.2.0. `families-oracles.log` verifies the scripts,
arguments, working directories and output. The manifest has 92 source
and 7,130 file digests. Its SHA-256 is
`69b134839586d36b1618c85f6f969c92e7c9cbb1d6e8c34144ea3733e5858706`.

`oracle-repeat.py` verified both complete manifests and compared
the data against the earlier `oracles-final30c` export. Only
`src/Plotting.jl` changed among the input hashes. All 6,539 text
arrays and 582 TOML files matched byte for byte. The only edits
in three further TOML files were the expected absolute cache paths.
In each of six HDF5 caches the electric field and rate arrays had
matching shape, type and bytes, with 65,536 finite samples per array.
See `oracle-repeat.log`. Retain the original exports separately.

### 2026-12-30 — Two full runs without a release library

**Keep** the optional checks visible in direct Julia runs. Both the
first copy (`workflow-nolib`) and the final copy (`workflow-absent`)
ran `python3 test/run_full_gate.py --max-workers 3` with
`AMALTHEA_RUST_SKIP_DOWNLOAD=1`, `AMALTHEA_NATIVE_GPU=off`,
`AMALTHEA_CUDA_BUILD=off`, `AMALTHEA_REQUIRE_CUDA_TESTS=0` and
`HDF5_USE_FILE_LOCKING=TRUE`. The files had separate depot prefixes.
The release library was absent before and after both runs. Of 396
final inputs the second copy matches all 395 applicable files.
The first copy preceded the [guard](#2026-12-30--native-rejection-and-observer-controls)
and [import](#2026-12-30--named-julia-test-imports) edits.

`nolib-all` and `absent-ready` each completed all 21 workers. The
139 item identities and 2,431 nested records matched exactly, including
occurrence, pass and skip counts. There were 10,266 passes, 88 skips,
zero broken assertions and no failed workers. The 30-skip Rust
bucket printed a Broken and Total column with no Pass column.
It contributed **zero** passes. The independent report check compares
these counts against the TOML output and actual worker assignment.

| Group | Passed | Explicit skips | Coverage retained |
|---|---:|---:|---|
| physics | 3,200 | 0 | All direct physics checks |
| rust | 526 | 84 | 31 installation, 425 manifest, 69 configuration and one FFI path check. Two PPT variants have separate guards in one item. |
| sim_interface | 644 | 1 | All three [non-Marcatili fallbacks](#2026-12-30--optional-library-and-required-preflight) |
| sim_multimode | 78 | 1 | Threaded callback checked in the separate four-thread run |
| sim_propagation | 70 | 1 | 15 instantaneous Kerr phase assertions before skipping its native comparison |
| io | 4,957 | 1 | Process participation and queue completion, with only concurrent native steps unavailable |
| fields | 618 | 0 | All field checks |
| examples | 173 | 0 | Syntax and selected numerical checks |

See `check-absent.py`, `check-absent-ready.py`, their verification
logs, and the `absent` columns in the [Julia register](test-audit/julia.tsv).
This is a developer checkout control. The required CPU gate and
required hardware checks are independent.

### 2026-12-30 — Final CPU and thread checks

**Keep** the 139 Julia identities. Ran
`python3 test/validate.py --all --max-workers 3` on the integrated
checkout at `4cb62814` with the uncommitted work present.
`complete-cpu-4/20261230T133324Z-cmulmgqz/summary.json`
records the command, local library preflight and artifacts. Release
library SHA-256
`4bd31157d7a8797f643127b68637a4ef4cac998ee6a0550ecda4551264fc7aac`.
The 21 workers ran 139 items, 2,714 nested sets, 15,355 passes,
44 explicit skips and zero broken assertions. The 44 consist of the
thread control below and 43 device paths. The CPU selection also
passed 103 Rust unit tests, seven build-policy tests and the queue
parent. The strict HDF5 run passed seven unit tests and the parent
using Julia's HDF5 library. It invokes the ignored child separately.

`gatecheck-cpu.log` verifies every assigned file and name, per-worker
command, thread setting, set record, summary, exit code, Cargo test
name and local library. The only assertion count changes from the
[preceding CPU runs](#2026-12-30--cpu-repeat-and-final-test-inputs)
were six additional configuration checks across three interface
solves, 14 checks across four scan lifecycles and nine checks across
the three concurrency scenarios. Both the membership and the direct
counts of every other record matched.

**Numerical evidence.** `gate-errors-cpu.log` and the three sets of
`-metrics.json` records compare 495 printed measurements per run.
Within each of eight metrics the sorted values were identical in
all three runs. These are the values printed by the shared helpers.
The [per-case rules](native-port/TESTING.md#4-per-phase-acceptance-criteria)
still apply to each test.

| Observation | Count | Extreme relative value |
|---|---:|---:|
| Accepted step error | 98 | maximum 2.50751e-6 |
| Accepted field error | 82 | maximum 1.49913e-5 |
| Requested position error | 82 | maximum 1.25018e-5 |
| Julia response effect | 101 | minimum 1.81000e-6 |
| Native separation from control | 101 | minimum 1.81069e-6 |
| Accepted profile error | 7 | maximum 1.58004e-7 |
| β₁ relative error | 18 | maximum 2.22045e-16 |
| HE12 spectral power fraction | 6 | minimum 2.00740e-5 |

The three largest step and solve errors above are the same coarse
N₂ envelope fixture. Its bounds are 5e-6 and 2e-5. With eight times
the time resolution the three errors were 3.89996e-8, 2.33162e-7
and 1.94442e-7. See `workers/rust_worker1.log` lines 455–460
and the [resolution check](#2026-12-29--envelope-resolution).
The [benchmark exclusions](#2026-12-30--numerical-admission-by-workload-and-size)
remain unchanged.

**Keep** the explicit callback checks with four Julia threads.
Ran `JULIA_NUM_THREADS=4 LUNA_BUCKET_TAG=sim_multimode LUNA_BUCKET_ITEMS=test_transmodal_julia_threading.jl julia --startup-file=no --project test/run_group_bucket.jl`.
Both `final-threads-30k` and `final-threads-ready` passed 23/23
with identical reports, including all four forced-GC checks, four
stateful-callback assertions and eight plasma scratch checks.

### 2026-12-30 — Standalone comparison smoke

**Keep** all 11 cases in `test/python_performance/cases.toml`. Ran
`test/python_performance/run.py --smoke` through the isolated CPython
3.14.6 interpreter with `-I`, `--python` pointing to that interpreter,
`--manifest` pointing to `build-30c/build.json`, and `--oracles`
pointing to the [fresh export](#2026-12-30--complete-julia-reference-export).
The output was outside the checkout. Verified the installed source
wheel, CPU library, Julia manifest, 143 build inputs, five harness
files and reference manifest before crediting the results. The report
command `report.py snapshot.json --output smoke-30.md` labeled the
data diagnostic only. One sample on a busy host gives no speed or
ranking evidence.

| Workload | Active comparisons | Relative effect against control | Largest check field error |
|---|---:|---:|---:|
| gnlse-kerr | 5 | 0.1310 | 8.033e-15 |
| gnlse-raman | 4 | 0.02395 | 2.922e-14 |
| gnlse-raman-refinement | 4 | 0.02403 | 4.592e-14 |
| gnlse-raman-refined | 4 | 0.02403 | 4.720e-14 |
| capillary-envelope | 4 | 0.02411 | 1.767e-11 |
| capillary-carrier | 4 | 0.01705 | 7.366e-12 |
| capillary-adk | 4 | 0.01133 | 7.367e-12 |
| capillary-raman | 4 | 0.001653 | 9.473e-7 |
| capillary-gradient | 3 | 0.01198 | 8.351e-12 |
| modal-envelope | 4 | 0.0006696 | 6.396e-15 |
| modal-vector | 4 | 0.0004464 | 6.374e-15 |

- Require a Julia control effect above 1e-5. Check cold public calls,
  fixed inputs and separate samples against their Julia fields at
  1e-6. Retain all three Raman resolutions. The largest error in
  all three field checks was 9.47324e-7 or less on the resident
  capillary Raman path.
- Keep the GNLSE callback separately. Its check reported 277 response
  calls and a 1.42e-15 difference from the built-in Python path,
  below 1e-13. Same-input RHS maximum errors were 8.82e-15 or less
  for 19 scalar and callback comparisons and 1.28e-15 or less
  for four modal comparisons. All saved times, frequencies and
  propagation positions matched exactly.
- Expected backend counts include the Julia reference. The Julia
  native request for `capillary-gradient` selected the preconditioned
  Julia fallback and supplied no native sample. Both modal auto
  cases used the Python RHS with the Rust stepper, projected fields
  and point evaluator. The forced Python path kept its Rust stepper
  with Python projection and point kernels. Keep these labels
  distinct from resident execution.
- `smoke-review.py` reread the data without the harness comparison
  functions. It verified 748 array digests, dimensions, types and
  finiteness, compared field and position values in 145 HDF5 files
  and recomputed errors from extended-precision sums of squares.
  All 44 active case and backend pairs passed. All 1,107 files
  matched after copying to `smoke-30/`. See `smoke-30-review.log`,
  `profile-smoke-30.log`, `smoke-30/snapshot.json` and `smoke-30.md`.

### 2026-12-30 — Plasma point sensitivity

**Keep** the calculated error bound in
`test_independent_modal[vector-gradient-real-python]` and
`check_plasma_point` in `python-native/tests/test_modal.py`.
The second radial node at 37% of the propagation length used
98.717% of its bound. The relative discrepancy was 8.75280e-12
against 8.86657e-12. The two input fields differed by 3.83e-16.
The comparison with identical component inputs gave 4.95e-16 or
less against 1e-13. The bound accounts for the observed difference
in the two prepared fields and its accumulation in the current and
polarization integrals. The separate checks of the intermediate
results are essential.

- Repeated the point calculation with 1, 2, 4 and 8 successive
  representable changes per sample towards positive and negative
  infinity, and towards and away from zero according to sign. All
  16 fields stayed within the input tolerance. The highest ratio
  of discrepancy to bound was 0.987173 or less.
- In memory, multiplied one returned component of
  `_PlasmaResponse.vector_components` at a time by `1 + 1e-7`.
  Changing the rate failed the isolated kernel check. Changing
  the fraction, current or polarization failed the corresponding
  elementwise bound. Reusing the same object after each intervention
  reproduced the original four measurements exactly.
- Ran `vector-margin.py` with `-I -B` under each installed wheel
  using the fresh Julia references and a separate cache directory.
  The logs `vector-margin-{checkout,source}.log` matched byte for
  byte. No tolerance change or extra long-running test is needed.

### 2026-12-30 — Installed package identity

**Keep** the two distinct build origins and validate each installed
extension against its own archive. Ran
`python3 python-native/tools/wheel_validation.py build --output "$d/build-30c"`
outside the checkout with the local offline tools. The CPython 3.14.6
manylinux_2_28 x86_64 builds used locked release dependencies with
CUDA disabled, empty Rust flags, Zig, `--auditwheel check` and
`auditwheel show`. See `build-30c.log`, `wheels-30c/build.json` and
`families-pre.log` for the 143 inputs and full hashes.

| Artifact | SHA-256 |
|---|---|
| Source archive | `7475976df60b6653192e764b2d7da8574ef0655d32c966692dd0ecbb24a4b35e` |
| Checkout wheel | `c4be244d4b47e6a9fe46019cbcef5e1ac43a07910506ae7d1ef14400a555527f` |
| Wheel from source archive | `da29ea22c48778968e9d419a4be84584bf95afc2130414a522db63dbba53d01a` |

- `installed-bytes.py` checks each wheel's complete ZIP directory and
  hashes and sizes from `RECORD`. Flipping one bit of the last
  extension byte in memory failed the check for each wheel. In all
  three test environments, verified the isolated interpreter prefix,
  package and extension origins, installed inventory and all 28
  package files against the corresponding archive. Both offline
  runs reported only loopback and a denied connection. Their 17
  example transcripts matched exactly. See `installed-bytes-first.log`.
- **Check the build location.** The two extensions differed by
  272 bytes in size. Both included 14 absolute Rust source paths.
  `extension-paths.py` found the same 72 exported symbols by name
  and type and the same five library dependencies. The machine code
  digests differed. The two Cargo manifests gained a readme entry
  on packaging. Both lockfiles, the build script and the Rust files
  matched. See `extension-paths.log`.
- `wheel-normalize.py` remapped both source roots for rustc. The
  resulting extensions still differed in size by 16 bytes. To
  control the build location directly, `wheel-same-root.py` staged
  the two input layouts successively at the same path, restoring
  ordinary flags and starting with a separate empty Cargo target
  and Zig cache for each. All 28 package files now agreed byte for
  byte. Both extensions had SHA-256
  `72e4f248017f0c9c68724e652063c00c160df4f379f613ae106cf2a499b03755`.
  The remaining differences in the archives were the generated
  CycloneDX serial number and timestamp and the corresponding
  `RECORD` entry.
- `wheel-build-proof.py` verified the 33 archive members of each
  of six wheels. After normalizing the build roots and those two
  generated fields, all six dependency inventories agreed on 34
  components and 35 dependency records. See `wheel-build-proof.log`
  and `wheel-{path,root}-control/`. These local controls explain why
  comparing extension digests across build directories would give
  a false alarm. They provide no cross-host guarantee. Only the
  two original wheels are credited with the installed tests.

### 2026-12-30 — Testing one report defect at a time

**Improve** the two report rejection tests and the release
assertion helper. The earlier malformed examples sometimes lacked
both a case name and a valid total, or had too few cases for the
release minimum. The tests passed even when the parser ignored the
particular outcome the test was meant to detect.

- `ReferenceValidationTests.test_junit_acceptance_fails_closed`
  in `test/test_python_native_validation.py` starts from an accepted
  named case with a matching count. Change just the child to
  failure, error or skip. Check each of the three suite indicators
  separately with a passing child. Distinguish empty, stray, short,
  duplicate and unnamed reports. Retain the same name in two
  different classes as a valid control.
- `GlibcReleaseChecks.test_raw_junit_failures_skips_collection_errors_and_truncation_are_rejected`
  in `test/test_release.py` changes one child or the collection
  error count in the complete 913-case source report. Require the
  parser diagnostic for that full count. Keep incorrect counts,
  malformed XML, an empty suite, a mismatched summary and short
  reports with matching summaries separate. Derive the mismatch
  from the actual minimum. The historical release minima are
  unchanged. Every current installed identity is checked below.
- `GlibcReleaseChecks.rejected` now requires a nonblank diagnostic
  for both global and individual interpreter failures, including
  cases where the wording depends on the platform. Retain specific
  messages where applicable. All 105 rejected reports in the local
  replay carried an explanation. The two deliberate blank-message
  substitutions originally passed and now fail.
- The fault check used an in-memory copy of `pytest_result` with
  one outcome omitted at a time. Both original methods passed for
  all ten faults. The revised methods rejected all ten and passed
  with the real parser. See `junit-sensitivity-{before,after}.log`,
  `release-blank-current.log` and `release-messages-{before,after}.log`.
  The two parser consumers and the parser itself are unchanged.

**Reconciliation.** Restored the verified CPU library before installing
the revised tests. `test-report-update.py` checked all 396 inputs
against the copies used for Julia and compared the Python syntax
trees. Only the two methods, one shared assertion helper and one
import changed. Keep `checkout-ready.sha256` for the Julia runs
and `checkout-junit.sha256` for the checkout after these edits.

Repeated the [tooling commands](#2026-12-30--tooling-isolation-and-dependency-validation)
with suffix `30m`. The three 3.12.3, 3.12.12 and 3.13.11 isolated
runs passed all 141 standard and packaging methods each. CPython
3.14.5 also passed the 13 comparison methods. Both unittest and
pytest passed 154 methods with 671 subtests. The method identities
and subtest counts were unchanged. After accounting for temporary
directories and the order of job names in a set, only the two
revised methods changed their subtest parameters. Reversed execution
passed without altering the working directory, environment or import
path. Both import orders had zero leaks. The nine individual selectors
passed 113 methods and the combined selection passed 41 plus all 53
Julia-backed tests with integration required and 84 subtests. See
`selectors30m/`, `tooling-final.json`, `tooling-reverse-30m.log`,
`pytest-tools-30m.xml`, `wrapper-ci-30m.xml` and `surface-30m.log`.

### 2026-12-30 — Required CUDA and skip reconciliation

**Keep** the dedicated hardware gate. Ran on the host with
`PATH=/usr/local/cuda-13.3/bin:$PATH AMALTHEA_REQUIRE_CUDA_TESTS=1 python3 test/validate.py --cuda --groups rust --max-workers 3`.
The CUDA library SHA-256 was
`c5288593fc1762bd0a4d10369257297e4daadb27e9ec5934dbd569203af97bea`.
The gate required a CUDA build, verified the checkout library and
used the same Cargo identities and Julia item selection as the CPU
Rust group. All 111 directly scheduled Rust tests passed, including
the parent that launches the ignored queue child. The separate
HDF5 selection passed eight checks using Julia's HDF5 library.

The three Julia workers ran 86 items and 531 nested sets.
**8,764 assertions passed, zero skipped and zero broken.** The 66
items with no device skip on the CPU retained the same records.
The remaining 20 items in 18 files had 527 passes and 43 skips
on the CPU, then 3,691 passes on this build. Some checks in the
group exercise CPU and Julia controls even on a CUDA host.

- `check-absent-ready.py` followed paths through each inventory.
  The [CPU gate](#2026-12-30--final-cpu-and-thread-checks) omitted
  43 device paths and the multithreaded callback path. Every one
  ran with zero skips in the appropriate configuration. The legacy
  `amalthea/tests/test_gpu_cuda.jl` has two hardware assertions
  for a valid handle and dispatch code 5. Its four CPU assertions
  and explicit skip cover the fallback branch.
- The [library-free run](#2026-12-30--two-full-runs-without-a-release-library)
  had 88 skips. Checked 66 against CPU execution, 21 against CUDA
  and one against the four-thread execution. For 55 the comparison
  has direct assertions at that path. For 33 it runs descendant
  sets. No skip lacked a passing counterpart.
- After recording the GPU hash, rebuilt the original CPU library
  in `amalthea/` with `CARGO_NET_OFFLINE=true RUSTFLAGS="" AMALTHEA_CUDA_BUILD=off cargo build --release --locked`.
  Its digest and the 396 Julia run inputs matched their original
  receipts. The subsequent [Python test fixture edits](#2026-12-30--testing-one-report-defect-at-a-time)
  leave all Julia and Rust code and inputs used by the runners intact.

**Numerical verification.** Rechecked the printed errors and effects
alongside the case-specific assertions. The table gives maxima,
rounded up. Device-only measurements are listed separately from the
common comparisons in the CPU entry.

| Check | Observations | Largest relative error | Acceptance or control |
|---|---:|---:|---|
| [Spatial plasma](#2026-12-27--cuda-spatial-plasma) | 9 | 1.334e-15 | 1e-10 |
| [Spatial Raman](#2026-12-27--cuda-raman-propagation) | 5 | 5.733e-7 | 1e-6 |
| Raman sum | 3 | 1.430e-15 | 1e-9, either omission changed the response by more than 0.023 |
| Envelope retry at the same distance | 1 | 9.240e-17 | 1e-12 |
| Adaptive field at the requested distance, matched fourth order | 13 | 2.001e-15 | Compare the same interpolation order |
| Accepted retry fields | 20 | 1.329e-7 | Per-case limits through 1e-6, with a separate evolution check |
| [Modal Kerr node arrays](#2026-12-27--modal-cuda-quadrature) | 8 | 1.342e-15 | Interior columns checked individually |
| Modal Raman against Julia FFT, vibration and rotation respectively | 2 | 4.435e-5 and 5.463e-6 | 1e-4 and 2e-5, same-method device comparisons at 1e-6 |
| Molecular carrier, vibration and combined | 3 | 1.228e-6 | 1.5e-6 |
| Molecular carrier, rotation | 1 | 2.010e-7 | 1e-6 |
| Molecular envelope, vibration | 1 | 1.251e-5 | 2e-5, see [resolution study](#2026-12-29--envelope-resolution) |
| Sampled silica | 1 | 1.185e-16 | 1e-10 |

The [mode-average controls](#2026-12-27--cuda-mode-averaged-fields)
again separated Kerr by 4.228e-4, ADK by 0.001525 and helium PPT
by 0.007050. Argon alone separated plasma by only 1.97e-15, so
retain helium for that requirement. The embedded fourth-order
choice changed the solution by 1.462e-10 against 1e-12. The largest
unmatched fourth- versus fifth-order interpolation gap was 1.495e-6
or less. Keep the matched-order comparison.

Across the 82 common accepted-field and 82 requested-distance
measurements, the maximum absolute difference between sorted
relative errors on the two builds was below 3.3e-18. Sorting is
an additional repeatability check. The tests themselves compare
each field to its own reference.

See `final-cuda/20261230T143254Z-hny8yhwk/summary.json`, the three
worker logs and `final-cuda-sets/`. Reconciliation evidence includes
`gatecheck-{gpu,restored}.log`, `gate-errors-gpu.log`,
`cuda-fields.log`, `absent-ready-verified.log` and
`restore-cpu-final.log`.

### 2026-12-30 — Tracking zero dispersion near vacuum

**Keep** the physical setup of `simple_interface/RDWemission_VUV_gradient.jl`.
The auxiliary zero-dispersion statistic has a
[separate defect](BACKLOG.md#zero-dispersion-near-vacuum).
The following reproducer needs no propagation or plotting.

```julia
using Amalthea: Interface, Modes, PhysData, Stats
ms = Interface.makemode_s(4, 1.5, 125e-6, :He, (0.8, 0.0),
                          PhysData.roomtemp, :full, true, false)
track = Stats.zdw(ms)
d = Dict{String,Any}()
for j in 0:2048
    z = 1.5*j/2048
    track(d, nothing, nothing, z, 0.0)
    if j in (2039, 2040, 2041, 2048)
        @show j d["zdw"] Modes.zdw(ms[4]; z)
    end
end
```

- Julia 1.12.6, Roots 2.3.0, one thread and FFTW estimate.
  At 1.494140625 m the fourth seed of 122.140573 nm gave
  `Roots.ConvergenceFailed`. The bounded search found 120.396408 nm.
  The second derivative changed sign within ±0.2 nm of the bounded
  zero at this and each of the next four positions. At the next
  position the previous finite seed recovered 120.151010 nm.
  `Stats.zdw` reused `NaN` and stayed at `NaN`, even upon returning
  to the entrance. A fresh tracker at the entrance found 206.564334 nm.
  A bounded search can also select a different zero. Agreement with
  the bounded method alone is insufficient to identify a branch.
- At 1.5 m mode two returned −7.388629 nm from a positive
  130.420930 nm seed. The bounded search returned `missing`.
  None of the four modes at constant 0.8 bar produced a negative
  or missing value. The single-mode and four-mode statistics agreed
  on the fourth mode at every position in both profiles.
- The first diagnostic expected the two lengths with a gradient
  to lose a root on a sparse grid. That assumption failed four
  assertions. All 312 other checks passed (`vuv-zdw-1.log`).
  A denser sequence changes the seeds. The 200, 2,048 and 16,384
  interval replays including the first position beyond the end
  passed 37,292 comparisons in `vuv-plateau-1.log`. Direct
  comparison with the raw solver and constant-pressure controls
  passed 8,206 checks in `vuv-seeds-1.log`.
  `vuv-physical-112.log` records the 21 local sign and recovery
  checks. `vuv-track-112.log` records 6,147 scalar, vector and
  constant-pressure comparisons. These counts describe diagnostic
  controls. The invalid outputs remain open.

**Check the other root calculation independently.** A 1.5 mm
control retained the original radius, modes, pressure gradient,
pump, save count, bandpasses and four plots. Its 201 spectral saves
were finite and changed through propagation. For each save, form
the real part of the Gram matrix of the four complex modal spectra.
Weight it with J₀ evaluated at the first four zeros scaled by
radius, divided by the absolute value of J₁ at each zero. Constants
cancel in the ratio to on-axis intensity. At half the reported
width, the largest deviation from 0.5 was 8.89e-16. The minimum
change across ±0.125 nm was 3.25e-6. Widths at all seven accepted
steps were finite. Replaying the actual accepted positions reproduced
the two caught convergence failures at the final step. The solve
and all four canvas draws completed.

The first two auxiliary scripts each failed one check. The first
saved field was at zero, the first statistic at 0.1 mm. The stored
`dz` was the proposal for the next step. Compare positions before
comparing widths and allow for rejected trials. See
`vuv-short1/{trace,radius-1,radius-2,radius-3}.log` and
`vuv-radius.jl`. The corrected check passed 1,036/1,036. The
shortened diagnostic is separate from full demonstration coverage.

Repeated `vuv-physical.jl` with Julia 1.11.9, Roots 2.3.0
and an independent compiled cache. All 21 controls passed.
The seeds, signs, bounded solutions, negative wavelength and
`NaN` recovery diagnostic matched the 1.12.6 output byte for
byte. See `vuv-physical-111.log` and `vuv-physical-112.log`.

The original long run on the live checkout exited on SIGSEGV.
The stack showed Julia's libunwind in `dwarf_readu32` while
recording a backtrace through `ijl_throw`. The exception in
flight was `ConvergenceFailed("Algorithm failed to converge")`.
During that run the local library and precompiled files had been
replaced. GDB warned about missing mappings and a version mismatch.
The exception is consistent with a missing zero-dispersion root,
but the calling site and cause of the signal remain unproven.
See `full-demos-b.log`, `vuv-first-{stack,bt,exception}.log`
and the [isolated run instructions](native-port/TESTING.md#full-julia-demonstrations).

### 2026-12-30 — Full installed suites

**Keep** both full installed runs. The release helper uses a
39-case output selection on the checkout build and the entire suite
on the source rebuild. The full checkout run establishes a direct
comparison of the two builds. Used CPython 3.14.6, pytest 9.2.0,
NumPy 2.5.5, SciPy 1.18.1, h5py 3.16.0 and CoolProp 8.0.0. The
[archived builds](#2026-12-30--installed-package-identity) and
[Julia references](#2026-12-30--complete-julia-reference-export)
retain their own provenance. Here `d` is the build directory recorded
in `$o/wheel-path`.

```bash
python3 python-native/tools/wheel_validation.py test \
  --manifest "$d/build-30c/build.json" --oracles "$o/oracles-final30d"
python3 "$o/runinstalled.py" "$o/oracles-final30d" \
  "$d/checkout-all-c/bin/python" "$o/final-checkout.xml"
python3 python-native/tools/check_validation.py pytest \
  "$o/final-checkout.xml" "$o"/wheels-30c/*-tests.xml
```

- All three XML reports passed validation with zero failures,
  errors and skips. Both full runs passed 1,000 cases in the same
  order. The selection passed 39, matching the output cases within
  both full runs. Both offline passes ran 17 examples. Each example's
  transcript matched. Rechecked installation paths and all 28 installed
  package files in each of three environments. The 143 build inputs,
  92 reference sources and 7,130 reference files still matched the
  recorded hashes. Confirmed all 21 exporter commands.
- Compared the two full transcripts. All 1,499 lines before the
  elapsed-time summary matched after omitting the XML report path.
  Parsed all 51 independent modal comparisons, including both
  backends where applicable. The following are the largest relative
  discrepancies in the matching logs.

| Modal quantity | Comparisons per build | Maximum |
|---|---:|---:|
| Initial field | 51 | 5.535e-16 |
| Linear operator | 147 | 3.728e-10 |
| Right hand side | 147 | 6.184e-10 |
| Point evaluation | 111 | 4.455e-15 |
| Interval | 49 | 2.404e-16 |
| Fixed trajectory | 49 | 1.183e-7 |
| Adaptive trajectory | 51 | 1.183e-7 |

The trajectory maximum was on the vector PPT case, within 1e-6.
The smallest of 18 measured feature effects was 1.96281e-5,
above 1e-5. The largest trajectory difference in three refinement
checks was 1.116e-10. Each of seven plasma cases had three axial
positions and three radial nodes. All 63 errors met their individual
bounds. The closest was the [vector gradient](#2026-12-30--plasma-point-sensitivity).

See `final-{checkout,wheels}.log`, `wheels-30c/`,
`validated-xml-final.log`, `families-all.log`,
`installed-bytes-final.log` and `wheel-cross-all.log`.

### 2026-12-30 — Comparing the Python wrapper before and after review

**Keep** the revised wrapper coverage, including the transition
decisions in the [wrapper review](#2026-12-26--julia-backed-python-wrapper).
The previous 33 tests and the current 53 ran against the same four
modules on CPython 3.14.5 with required Julia integration, one
thread, the checkout CPU library and fresh scratch directories.
All cases passed. Confirmed each case against collection, execution
order, XML and its inventory.

- `py-coverage.py` registered CPython line and left/right branch events.
  It restricts events to the package paths and records unique
  instruction and destination offsets per code object. The small
  control distinguishes both arms of an if, including separate edges
  on a shared line in the caller. The first self-check counted only
  the two function edges and overlooked both module assertions.
  The corrected control verified all four on both interpreters
  (`probe-python314{5,6}.log`). These are observed paths in the
  current process. No percentage of every possible path is implied.
- The first original-suite run emitted an unregistered integration
  marker warning because the temporary project lacked its pytest
  configuration. Rechecked the unchanged `python/pyproject.toml`
  against the revision, supplied it explicitly with `-c` and ran
  all 33 cases again. No warning and identical coverage JSON.
- Preserved all 128 observed package lines and 45 conditional edges.
  Added eight lines and 22 edges. These include Julia executable
  selection, symbol and tuple conversion, fallback access to output
  keys and the original value when array conversion is inapplicable.
  See `coverage-wrapper-{before-configured,after}/`,
  `py-wrapper-delta.{json,log}` and
  `python3 "$o/py-lines.py" wrapper before-configured after`.
- **Check isolation.** Reversed the 53 cases after collection in a
  fresh process, including the real integration cases. All 53 passed
  in the exact reverse order. No individual case left changes in
  the environment, working directory, import path, NumPy error
  handling or print options after teardown. At process shutdown
  pytest removed its own `PYTEST_VERSION` variable. Verified file
  fingerprints before and after. See `reverse-setup.py`,
  `reverse-plugin.py`, `wrapper-reverse/` and
  `reverse-wrapper-checks.log`.

### 2026-12-30 — Rust coverage after consolidation

**Keep** all [Rust decisions](test-audit/rust.tsv). Both comparisons
reached every previously observed source line in the matching CPU
build. For a supplemental line check, reconstructed the original
test sources from the starting revision and preserved worktree
changes. Used separate source and target directories for each
build. Verified the extracted originals against the initial files.
The Rust 1.98.1 toolchain uses LLVM 22.1.8. Downloaded its
`llvm-tools-preview` archive to the local evidence directory, checked
the SHA-256 against the installed toolchain manifest and extracted
only `llvm-profdata` and `llvm-cov`. Both returned the expected
version (`llvm-check.log`). No toolchain installation changed.

- Used `AMALTHEA_CUDA_BUILD=off RUSTFLAGS="-C instrument-coverage" cargo test --locked --release --offline --lib --tests --no-run --message-format=json`.
  Ran each resulting binary with `--test-threads=1 --nocapture`,
  a private home, the same FFTW library and Julia's resolved HDF5
  library with `AMALTHEA_REQUIRE_HDF5_TESTS=1`. Compared identities
  against both Cargo listings. Original 107 library, five build,
  one parent and its ignored child. Revised 103 library, seven
  build, one parent and its ignored child. All ran successfully
  twice. Every process test run produced 13 queue profiles.
- An initial merge across binaries emitted 24 and 32 mismatched
  function warnings. Discard those aggregate numbers. The build
  policy binary includes the source from `build.rs`. The new
  library suite also spawns four separate opt-in controls.
  Repeated with one directory per executable. Matched the original
  profiles to the repeat using the embedded binary signatures.
  Merged and exported each binary separately. All 12 exports
  were free of warnings. Both passes agreed exactly on the sets
  of lines hit by each executable.
- Compared application and build sources after excluding test-only
  modules, mock fields, observers, blank lines and comment lines.
  Matched the same cuFFT destruction call with its return value
  bound for observation. The correspondence covered 17,773 lines
  across 23 Rust files. The compiler reported the same 14,158
  instrumented lines in both builds. The revised tests retained
  all 5,312 previously hit lines and reached 627 more, including
  444 in `native.rs`, 68 in `dispatch.rs` and 28 in `build.rs`.
  This is a supplemental CPU measure. The [device gate](#2026-12-30--required-cuda-and-skip-reconciliation)
  and numerical controls establish other requirements.

Evidence in `coverage-rust-{before,after}/`, `coverage-rust.py`,
`coverage-rust-split.py`, `rust-lines.py`, `rust-lines-all.log`
and `rust-line-delta.json`.

### 2026-12-30 — Isolating the tooling fixtures

**Improve** two rejection tests. Replaying discovery in a temporary
source tree with no Git metadata failed in exactly these methods,
both before review (122 methods) and after the earlier repairs
(154 methods). Git failed before either intended check ran. See
`coverage-tooling-before/no-git.log` and
`coverage-tooling-after.log`.

- In `test/test_apple_diagnostic.py`,
  `AppleAcceptance.test_real_non_apple_invocation_records_failure`
  starts an isolated Python child in a temporary directory. Supply
  a deterministic answer only for the revision query. Run the
  script as main, using the real argument parser, host and output
  directory. Require exit 1 with the native Apple Silicon message,
  a completed failure record with the revision, host and correct
  script digest, and no execution log or measured results. The
  unmodified command in the checkout also refused this Linux host
  with the real revision and 25 source hashes (`live-apple-refusal/`).
  Neither check qualifies an Apple run.
- In `test/test_python_native_validation.py`,
  `WheelValidationTests.test_test_stage_refuses_unfinished_build_before_environment_creation`
  rejects both an unfinished build with the supported format and
  a completed build with an unknown format. Supply a revision,
  require the build diagnostic, forbid both oracle verification
  and command execution, and check that only the manifest exists.
  The first probe that created an environment during rejection
  made the next variant raise `FileExistsError`. Give each variant
  a fresh directory.
- `archive-independent.py` replayed both controls in private copies.
  All eight Apple substitutions failed on the relevant assertions
  (revision, digest, host, status, premature execution, stray results,
  exit or completion). Both manifest variants rejected each of five
  faults (early environment, extraction, reference lookup, execution
  or wrong diagnostic). All ten were assertion failures with no
  setup errors. See `archive-sensitivity{,-first}.log`,
  `archive-probes-first/` and `archive-probe-*.log`.
  The 154 methods passed with 673 subtests in both forward and
  reversed runs, and without a Git directory. See `pytest-tools-30p.xml`,
  `tooling-reverse-30p.log` and `coverage-tooling-independent/`.
  The [transport checks](#2026-12-30--transported-test-counts) below
  add three more subtests.

### 2026-12-30 — Transported test counts

**Improve** `CollectionChecks.test_failed_skipped_or_truncated_tests_rejected`
and factor out `write_test_report` in `test/test_wheel_collection.py`.
The original one-case XML both fell below the minimum and disagreed
with the summary. The first repair made the totals agree. Comparing
Python branch outcomes then showed the equality rejection at
`collect.py:138` had lost its only exercise.

- Use otherwise valid reports at each historical threshold (32
  checkout, 913 source). Increase only the summary by one. Separately
  produce matching summary and XML one below the threshold. Keep the
  three full reports with one unsuccessful outcome from the first
  repair. Every variant has a clean directory. Thresholds and the
  collector are unchanged.
- Omit the equality check or lower the threshold by one for one
  artifact at a time. All four substitutions escaped the first
  repair. Each now fails exactly its intended subtest. Unmodified
  controls passed. See `transport-probe-{before,after}.log`.
- Repeated the [selection and isolation checks](#2026-12-30--tooling-isolation-and-dependency-validation)
  with suffix `30q`. The three earlier Python versions passed 141
  methods each. Python 3.14.5 passed 154 including comparisons.
  Unittest and pytest passed 154 methods with 676 subtests.
  The nine direct selectors passed 113 methods. The combined
  selection passed 41 plus all 53 required Julia integration cases
  with 84 subtests. Reversed order passed with unchanged directory,
  import path and environment. Both import orders had zero leaks.
  See `isolated-*-30q/`, `selectors30q/`, `tooling-final.json`,
  `pytest-tools-30q.xml`, `wrapper-ci-30q.xml`,
  `tooling-reverse-30q.log` and `surface-30q.log`.
- Compared Python 3.14.5 line and branch events in the runner,
  excluding child processes. The original 122 methods with 368
  subtests passed with revision metadata. The reviewed suite passed
  in a fresh source copy without it. All 883 lines and 618 branch
  outcomes in the eight unchanged files remained covered, with two
  more outcomes. All 949 matching executed lines in the nine
  modified files remained covered. The 61 unmatched lines belonged
  to revised validation, timing, worker, reporting, host and import
  checks. Exclude them from the line comparison. The separate
  interpreter runs exercise both packaging imports. Nine more
  modules ran. Total observed lines increased from 1,893 to 3,099
  and branch outcomes from 1,116 to 2,014. See
  `coverage-tooling-{before,transport}/`,
  `tool-lines-transport.log` and `tool-line-transport.json`.
  `transport-inputs.py` compared all 396 checkout inputs. Only this
  Python test module changed after the Julia copies were separated.

### 2026-12-30 — Callable transverse fields

**Improve** the shared `check_normalisation` in
`test/mode_normalisation.jl`. The independent cubature of the raw
vector correctly decouples `Modes.N` and `Modes.Aeff`. Comparing
physics line coverage before and after the consolidation also
showed that the new integrals bypassed the callable versions
of the fields. Exercise them explicitly in `test_capillary.jl`
and `test_rect_modes.jl`.

- For every mode, use an asymmetric off-axis point. Check the raw
  vector exactly against the direct call and the normalized vector
  and magnitude against the independent second moment. Retain
  1e-7 for the HE sweep and the square root of machine epsilon
  elsewhere. There are 64 HE, two TE/TM and three tapered circular
  cases, 36 rectangular cases and six rectangular taper positions.
- The focused physics bucket passed 1,101/1,101 assertions.
  `callable-field-controls.jl` checked sign reversal, omission of
  one component, a 10% normalization error and losing the captured
  longitudinal position. The 64 controls passed, including 50
  deliberate failures collected inside isolated test sets. The
  smallest relative effect of a stale position was 0.03889.
  See `field-callable-pair.log` and `fields-control-1.log`.
- The full CPU physics group passed all 3,533 assertions on 14
  items. `counts-callable.py` compared each of 412 item and nested
  records against the previous run. Each of 111 geometries gained
  the three checks. Only the circular and rectangular normalization
  sets changed, by 207 and 126 assertions respectively. See
  `counts-callable-physics.log` and `complete-cpu-5-sets/`.

### 2026-12-30 — Assertions in shared helpers

**Keep** the following delegations. A final scan of the 139 Julia
item bodies, 112 Rust functions and 406 Python definitions flagged
bodies without a local assertion. Traced each to its checks and
matched it to the review register and the appropriate run.

- **Julia** — 62 items call 33 shared checks, including the
  function passed directly to `with_backend_defaults` for the
  fifth-order dense geometries. All 43 CPU items have successful
  assertions. For all 19 device items the strict run adds successful
  assertions to the CPU result. Use the [full skip comparison](#2026-12-30--required-cuda-and-skip-reconciliation)
  to distinguish an exercised branch from a guard.
- **Rust** — `check_replacement` verifies each injected failure
  and the surviving CUDA response. `compare_plasma_scan` verifies
  the prefixes, boundaries and independent series on the device.
  `compare_split` checks both lengths and calls `same_bits` on
  both components. `check_noise` checks pointer and length errors
  and success. Matched all four functions to both Cargo reports
  with FFTW explicitly selected and the GPU required on its run.
- **Python** — 19 definitions account for 108 cases. There are
  90 independent propagation checks through `check_case`, two
  refinements, four adaptive restarts, two configuration checks,
  nine release rejection methods and one isolated import check.
  The import assertion runs in a child with exit checking and a
  timeout. The nonempty `held` list assertion protects the following
  array and thread checks from an empty callback sequence.
- **Conditional execution** — The wrapper catches initialization
  errors and calls `_unavailable`. Its three tests name pytest's
  specific outcome classes. Integration was required. Both HDF5
  import guards ran with h5py installed. The non-Apple rejection
  ran on Linux. No Python case in the final selections was skipped.

Evidence in `check-assertions.py`, `shared-assertions.py`,
`static-controls/` and the corresponding logs. The static scan
identified questions for review. It could not establish correctness
or backend selection on its own.

### 2026-12-30 — Python 3.11 integration and workflow selection

**Keep** the combined Python selection and distinguish cases from
subtests in the [validation guide](native-port/TESTING.md#5-commands).
Verified the archived CPython runtimes against the repository's
pinned SHA-256 values and sizes before extracting to a private
temporary directory. Also verified the ten preserved dependency
wheels for each interpreter against local provenance. See
`runtime-verify.py`, `runtime-verify.log` and
`linux-wheel-inputs.json`. The original runtime and release files
were read only.

- For 3.11.17, downloaded six wheels from public PyPI at the versions
  used by the 3.14.5 wrapper checkout, including juliacall 0.9.34 and
  juliapkg 0.1.23. The initial sandbox DNS query failed. The host
  download succeeded. Saved the pins and digests in `bridge-pins.json`.
  All subsequent installation was offline. Installed
  `python[test]` editable in a private environment with NumPy 2.4.6,
  h5py 3.16.0 and pytest 9.1.1. `pip check` passed.
- My first copy excluded the standalone tools imported by the
  comparison runner. Collection stopped on `_validation` in
  `bridge-311.log`. Added the standalone files and verified 525
  checkout inputs before and after. The
  [combined wrapper command](native-port/TESTING.md#5-commands)
  with required integration ran the same 53 wrapper and 41 tooling
  cases as 3.14.5, in the same order. All 94 passed with 84 subtests,
  including the four real integrations. See `bridge-install.log`,
  `bridge-source.json`, `bridge-311-complete.{log,xml}`,
  `wrapper-ci-30q.xml` and `bridge-comparison.log`.
- The smaller wrapper tree also lacked `CITATION.cff`. All 23
  errors in a separate release tooling check came from that missing
  input (`bridge-311-tooling.log`). In the complete 637-file
  source copy without Git metadata, `python -I -m unittest discover -s test -p 'test_*.py' -v`
  passed the same 154 methods on 3.11.17. The nine direct workflow
  invocations on 3.14.8 passed all 113 selected methods in the same
  order. See `bridge-311-tooling-full.log` and `linux-314-*.py-full.log`.
  The missing inputs were errors in the temporary setup. Retain
  the actual consumers and the citation checks.
- The two combined pytest reports each contain 94 case elements and
  a suite total of 178. The 3.14.5 tooling report contains 154 case
  elements and a total of 830. The differences are exactly the 84
  and 676 subtests. The wheel suite has distinct parameter IDs, with
  one element per case. Keep the wheel verifier's exact count rule.

### 2026-12-30 — Full example inventory

**Keep 43 demonstrations and improve 10.** All 53 now have a
successful full execution, including drawing the open figures.
The [example register](test-audit/examples.tsv) identifies each
script, its purpose, the earlier failures and the specific passing
batch. Keep these results separate from the one Julia scheduler
item. That item checks all 53 scripts for syntax and runs ten
shortened simulations with 100 numerical and output checks.

- `exercise_examples.py` partitions the scripts and CSV inputs into
  fresh directories. Each batch executes
  `julia --startup-file=no --project=. PATH/low_level_interface/run_all.jl`.
  Each original script runs in a fresh Julia process and working
  directory at its specified physical length. Used PyPlot with
  the Agg backend. The [negative control](#2026-12-30--drawing-the-full-examples)
  checks that errors deferred until drawing are reported.
- Matched the selected scripts, start records, failures, aggregate
  exception and process exit in 15 batches. Retain the failed batch
  records. The seven drawing batches selected all 53 scripts exactly
  once. The three radial scripts and the rectangular script failed
  in two of those batches. Reran all four after repair. Also
  replaced the passing step-index result with a fresh full run after
  correcting the duplicated measurement plane. Every failure is
  accounted for and each script has one selected passing result.
- `demo-source.jl checkout` passed 187 checks. Of the 58 files
  including the runner and four CSV inputs, 50 matched the first
  drawing copy byte for byte. Three differed only by an inactive
  plotting suggestion, with identical Julia syntax trees. The
  remaining five were the scripts rerun above. See
  `demo-source-checkout.log`, `inventory-demos.log` and
  `full-demos-*.{json,log}`.
- The unchanged VUV example passed the full isolated render
  (`full-demos-render-vuv`). The [earlier signal](BACKLOG.md#julia-signal-during-the-vuv-example)
  and [zero-dispersion diagnostic](BACKLOG.md#zero-dispersion-near-vacuum)
  remain separate findings. A successful draw does not validate
  every physical statistic.

### 2026-12-30 — Integrated CPU and fallback results

**Keep** the [callable checks](#2026-12-30--callable-transverse-fields)
and the separate operating modes in the [case register](#review-register).
The following local runs used Julia 1.12.6 with the 139 items from
the original serial and parallel inventories. All item and set records
had zero broken assertions.

| Configuration | Items | Nested sets | Passed | Skipped |
|---|---:|---:|---:|---:|
| CPU native, all eight groups | 139 | 2,714 | 15,688 | 44 |
| No release library, all eight groups | 139 | 2,431 | 10,599 | 88 |
| [Required GPU](#2026-12-30--required-cuda-and-skip-reconciliation), Rust group | 86 | 531 | 8,764 | 0 |
| [Four Julia threads](#2026-12-30--final-cpu-and-thread-checks), callback item | 1 | 3 | 23 | 0 |

- `python3 test/validate.py --all --max-workers 3 --log-dir "$o/complete-cpu-5"`
  rebuilt the checkout library. Its SHA-256 matched the
  [previous CPU run](#2026-12-30--final-cpu-and-thread-checks).
  Verified the ten commands, 21 worker assignments, 111 direct
  Rust cases, queue child execution and eight strict HDF5 results.
  The Cargo cases and all 86 Rust-group Julia identities matched
  the required device run. See `20261230T154047Z-1m17zf9z/summary.json`
  in that directory and `gatecheck-5.log`.
- Ran `python3 test/run_full_gate.py --max-workers 3` in the
  isolated copy with downloads disabled and the release library
  absent before and after. See `absent-separated.log` and
  `absent-separated-sets/`. Compared with the prior CPU and
  no-library runs respectively, the only differences across
  2,853 and 2,570 records were the expected 207 circular and
  126 rectangular mode checks. See `counts-callable-groups.log`.
- Checked all 88 skipped paths by source, item, nested path and
  occurrence. Found 66 exercised on the CPU, 21 on the GPU and
  one with four threads. A single absent-library guard can cover
  several device checks. All 43 CPU device skips and the single
  CPU thread skip were exercised. Retain the different assertions
  for the unavailable and available dispatch paths. See
  `absent-new.log` and `absent-separated-exercised.tsv`.
- All 495 printed numerical measurements in eight categories
  matched after sorting within each category across the last three
  CPU runs. The [extrema and limits](#2026-12-30--final-cpu-and-thread-checks)
  are unchanged. See `gate-errors-cpu5.log`.
- Rechecked both staged copies, the current 396 inputs and
  the isolated copy without the library. The only subsequent
  difference from the staged native copy was
  `test/test_wheel_collection.py`, exercised in the
  [tooling tests](#2026-12-30--transported-test-counts).
  See `transport-inputs.py` and `separated-deltas.py`.

### 2026-12-30 — Physics with and without reporting

**Keep** the two [callable field cases](#2026-12-30--callable-transverse-fields)
in the ordinary physics selection. The same 14 items passed on
Julia 1.11.9 and 1.12.6 with 1,882 and 1,651 assertions in the two
workers, 3,533 total. No skips or broken assertions.

- Ran `python3 test/parallel_group_tests.py --group physics --max-workers 2 --ci`
  with the Linux workflow flags on this host. Confirmed identical
  selections, environment overrides, thread limits and counts.
  The ordinary runs in `plain-111/` and `plain-callable/` omitted
  `AMALTHEA_TEST_REPORT_DIR`. The earlier 1.11.9 copy used for
  `jl111-callable/` still imported the unused `@test_throws` in
  `test_ionisation.jl`. Repeated the detailed run in `reports-111/`
  with the final sources. Verified 396 files before and after.
  Only the resolved manifest differed from the 1.12.6 inputs.
- Compared the resulting item and nested counts with
  `complete-cpu-5-sets/` and `jl111-callable/sets/`. Every one
  of 412 paths and occurrences agreed. LCOV again omitted
  `test/test_simplefibre.jl`, although all eight constructor
  and six method checks ran. Retain the separate case reports
  for this reason. See `plain111.log`, `reports-111-checked.log`
  and the [first two-version comparison](#2026-12-30--linux-physics-on-two-julia-versions).

### 2026-12-30 — Standalone tests in reverse order

**Keep** the [installed selections](#2026-12-30--full-installed-suites)
and [modal consolidation](#2026-12-29--modal-propagation-and-callbacks).
Ran `python3 "$o/reverse-setup.py" standalone standalone-reverse`
using CPython 3.14.6 in the checkout wheel environment. Used fresh
temporary and XDG directories and disabled plugin autoload and the
pytest cache. Rechecked 33 test and helper files and verified the
Julia references before and after.

- Matched the register, ordinary collection, reversed invocation
  sequence, teardown records and both XML reports. All 1,000 passed.
  Compared the printed numerical output as a multiset after removing
  progress dots, run times and report paths. All 1,498 rows including
  repeats matched. See `standalone-reverse.log`, `standalone-reverse/`,
  `final-checkout.{log,xml}` and `reverse-standalone-checks.log`.
- No case left changes in environment variables, working directory,
  import path, NumPy error handling or NumPy display settings.
  Pytest removed its own `PYTEST_VERSION` at shutdown. No files
  remained in the isolated XDG directory.
- The combined `test_independent_modal[full-plasma-real-python]`
  took 2,352 seconds in ordinary order and 3,220 seconds in reverse
  on a shared host. Keep the fixed solve shared with the refinement
  check. The latter measured 21,604, 73,650 and 171,656 evaluations
  with default GK21, tighter GK21 and independent GK15 respectively.
  Their RHS errors fell from 3.19e-8 to 4.52e-12, with a trajectory
  error of 1.60e-14 on the refined solve. Each check protects a
  distinct tolerance or rule. The elapsed times describe local
  test cost only.

### 2026-12-30 — Full VUV field and diagnostic replay

**Keep** the full demonstration and the separate
[dispersion investigation](BACKLOG.md#zero-dispersion-near-vacuum).
Replayed all 13 expressions in the original source with seed
`0x20261230`, one Julia thread, FFTW estimate and the same checked
CPU library before and after. The actual stepper was
`RK45.PreconStepper`. All 2,049 × 4 × 201 complex field entries
were finite. The saved grid increased from 0 to 1.5 m. All four
canvases drew. Inspected the two propagation plots and the two
temporal plots. The line plots distinguish the whole pulse from
the bandpass. The four PNG files have valid checksums, dimensions
and distinct contents.

- Of 5,023 trials, 4,884 produced accepted-step statistics.
  The [independent radial calculation](#2026-12-30--tracking-zero-dispersion-near-vacuum)
  at the 201 saves gave widths from 94.02 to 118.75 μm. The largest
  absolute error at half maximum was 7.78e-16. The smallest change
  across the bracket was 2.82e-6. All 10,792 checks passed, including
  the replay at the accepted positions and the constant fill control.
- The numerical diagnostic reproduced four negative wavelengths
  for mode two, starting at 1.4985523 m,
  and a missed zero for mode four starting at 1.4941084 m. At the
  first events the bounded searches returned 138.8722 and 120.4061 nm
  respectively. The problem occurs inside the guide. Count the last
  accepted step at 1.500384 m separately from the final saved field
  at 1.5 m. Only at that last accepted step did mode one go negative
  and mode three return `NaN`.
- This diagnostic exercised the same convergence exception with no
  process signal. It does not determine the cause of the
  [earlier crash](BACKLOG.md#julia-signal-during-the-vuv-example).
  Evidence in `trace-vuv.jl`, `vuv-radius.jl`, `vuv-trace1/`
  and `vuv-review.log` including the source and library checks.

### 2026-12-30 — Prebuilt gas modes and oscillator shape

**Improve** the [non-Marcatili interface case](#2026-12-26--interface-and-aliases)
in `test/test_interface.jl` and the [Raman case](#2026-12-26--propagation)
in `test/test_raman.jl`. The wrapper modes and scalar oscillator have
independent setup checks. Retain their propagation and integral checks.

- The Vincetti constructor warned in both the original and revised
  runs. With the 15 μm tube radius, the six resonators should just
  touch. Computed gap −3.39e-21 m. The prebuilt mode also used
  vacuum dispersion while `prop_capillary` supplied argon for the
  nonlinear response. Use 10 μm tubes and a 15 μm core, verify
  a 5 μm gap and specify argon at one bar in both places. Keep
  the vacuum constructor as the comparison at 800 nm.
- The first probe tried to order a complex index. Use the real
  part for phase. Julia 1.11.9 and 1.12.6 each passed the seven
  geometry and index checks after that correction. The relative
  increase over the gas index shift was 0.000351. The fractional
  increase for a fixed tube geometry is bounded by
  `(u₁₁ / (ka))²`, where `u₁₁` is the first zero of J₀, `k` the
  vacuum wavenumber and `a` the core radius. Checked that the
  effective radius exceeds the core radius and this squared ratio
  is below 0.001 for this launch.
- Compare the energy at every accepted step with the launch.
  Peak relative deviations were 3.60e-9 for Vincetti and 0.00138
  for Zeisberger. Keep 1e-6 and 0.01 respectively for this
  [dispatch control](native-port/PLANS.md#checking-prebuilt-modes-during-propagation).
  The default HE11 lost 58% of the energy. Replacing just the
  gas-filled core with vacuum preserved the energy to 3.56e-9.
  This is why the separate index check matters. See
  `vincetti-mode-{111,112}.log` and `vincetti-check-{111,112}.log`.
- For the scalar oscillator, LCOV omitted the function declaration
  in a revised run. The executable body was hit 32,653 times by
  the original propagation group and 139,652 times by the revised
  group. Reviewed both uses. Unit area alone cannot check the
  normalized response shape. Require zero at −2.5 fs, then the
  signed amplitudes at 2.5 and 107.5 fs with a 1e-13 relative
  bound. Use the independent integral normalization and the
  known signs at those phases.
- `julia --startup-file=no --project "$o/vincetti-tests.jl"`
  passed 40 controls. Four separate substitutions in the mode
  test each produced the intended assertion failure. Both the
  1% frequency increase and the 4% coherence time decrease retained
  a unit integral but failed both signed samples. Substituting
  a positive-time value at the negative sample failed the causal
  check. See `vincetti-tests-one.log`.
- The exact item selections with `test/run_group_bucket.jl` passed
  23 and 20 assertions respectively with and without the library.
  The latter reported one dispatch skip. Matched all 12 item and
  nested records against the last full runs. The only changes were
  three more Vincetti, one Zeisberger and three oscillator assertions.
  The gap warning disappeared. See `vincetti-{checkout,raman-checkout}.log`,
  `vincetti-no-lib-*` and `counts-six-no-lib.log`.

### 2026-12-30 — Standalone coverage after consolidation

**Keep** the [standalone transfers](test-audit/transitions.tsv).
The 974 original cases and the 1,000 revised cases passed with no
failures, errors or skips. Used the same installed checkout wheel,
CPython 3.14.6 and separate private copies of the verified Julia
reference data. Verified the reference data before and after, along
with every test module's checksum. Used private working directories,
homes, caches and temporary files. Both runs used the same monitoring
callbacks as the [wrapper comparison](#2026-12-30--comparing-the-python-wrapper-before-and-after-review).

- The actual invocation sequences matched the corresponding XML
  reports, original collection and current collection. The new
  sequence also matched the ordinary order recorded before the
  [reversal](#2026-12-30--standalone-tests-in-reverse-order).
- All 25 monitored package modules matched their checkout hashes.
  Retained all 2,762 previously executed lines and all 1,893
  conditional branches. The revised suite reached 2,782 lines and
  1,937 branches. Of the 20 newly executed lines, three return grid
  aliases and 17 reject invalid input or results. These include
  complex plasma fields, changed integrand dimensions, nonfinite
  spatial points and incorrect modal shapes. All 44 new branch
  outcomes are listed in `py-standalone-delta.json`.
- These counts cover Python code in the installed package. The
  [Rust comparison](#2026-12-30--rust-coverage-after-consolidation),
  numerical checks and case transfers cover separate questions.

Ran `python3 "$o/py-compare-run.py" standalone STAGE ''` for both
`before` and `after`, then `python3 "$o/py-lines.py" standalone`.
See `coverage-standalone-{before,after}/`, the corresponding logs
and `py-standalone-delta.log`.

### 2026-12-30 — Repeating the VUV demonstration and focused checks

**Keep** the full [VUV demonstration](test-audit/examples.tsv).
Both unchanged runs reached the end of the 1.5 m example in the
isolated environment. Each selected that script alone and returned
zero, without the earlier signal. The two completion records give
11,648.2 and 7,003.9 seconds on a shared host. These elapsed times
only identify the runs. `python3 "$o/vuv-review.py" repeat` also
checked the [separate diagnostic replay](#2026-12-30--full-vuv-field-and-diagnostic-replay).
See `full-demos-render-vuv{,-repeat}.{json,log}` and
`vuv-review-repeat.log`. Keep the [unexplained signal](BACKLOG.md#julia-signal-during-the-vuv-example)
and [dispersion error](BACKLOG.md#zero-dispersion-near-vacuum)
open as distinct findings.

**Keep** the [new interface and oscillator checks](#2026-12-30--prebuilt-gas-modes-and-oscillator-shape).
Ran both named items with `julia --startup-file=no --project test/run_group_bucket.jl`
on Julia 1.11.9. All 23 interface and 20 oscillator assertions
passed, matching Julia 1.12.6 across all 12 item and child paths.
The 1.12.6 copy without the library also passed all 43, with
one additional dispatch skip. Verified the inputs before and after
both isolated runs. See `counts-six-pairs.log`, `vincetti-checked.log`,
`vincetti-lts2-*` and `vincetti-no-lib-*`.

**Interrupted local runs.** Exit 143 ended the first 1.11 pair,
the 3.11 wheel run and the serial Julia run with the revised gas
fixture. A later interruption with the same exit code ended the
original example coverage worker, the revised propagation coverage
workers and the no-library gate. The cause is unknown. Preserved
the incomplete records in `terminated-1652.json` and
`terminated-1716.json`. Count only complete retries of the affected
checks. For grouped coverage, retain earlier completed groups with
matching input hashes and rerun the interrupted group in full.

### 2026-12-30 — Explicit tube overlap warning

**Improve** `test/test_antiresonant.jl`, item `Antiresonant`, set
`Vincetti Model`. The original interface setup happened to execute
the negative-gap warning once at nominal contact. After the
[interface correction](#2026-12-30--prebuilt-gas-modes-and-oscillator-shape)
it never did. Preserve the behavior explicitly. For six tubes, the
gap is the core radius minus the tube radius. With a 3 μm core, require
the negative-gap warning at 4 μm and no warning at 1.5 μm. The invalid
geometry stops at construction. The original finite nonnegative loss
check uses the valid mode. Removed an unused assignment to the gap.
The independent positive-spacing check on eight tubes remains.

- Extracted both log assertions from the proposed test into a local
  diagnostic. The ordinary pair passed. Making the overlapping case
  silent, warning for valid tubes or matching unrelated text failed
  one check each. Swapping the inputs failed both checks. Confirmed
  the five mismatches by case and the three emitted warnings. Both
  Julia 1.11.9 and 1.12.6 passed all 20 diagnostic checks. The first
  diagnostic assumed a `:test_logs` result type. Julia records each
  mismatch as `Test.Fail` of type `:test` in a default set. Fixed
  the diagnostic and checked the actual log records as well.
  See `gap-guard.jl`, `gap-controls-{111,112}-guard.log`,
  `warning-control.py` and `warning-initial.log`.
- Ran `python3 test/parallel_group_tests.py --group physics --max-workers 2 --ci`
  locally on the isolated candidate with Julia 1.12.6, no optional
  report directory and the CPU library. Both workers passed, 3,535
  assertions across 14 items, up from 3,533. LCOV recorded one hit
  on `src/Antiresonant.jl` at the warning. The worker log was quiet
  about the gap. Verified all 396 inputs before and after the group.
  Applied the same file to the checkout and checked the hashes against
  all three staged configurations. See `counts-seven-sample.log`,
  `plain-gap/physics_worker0.coverage.info`, `gap-confirm.log` and
  `gap-stage-check.log`.

**Controls before the two new log assertions.** The serial run of
the [callable field revision](#2026-12-30--callable-transverse-fields)
matched its parallel run at 15,688 passed and 44 skipped.
After the gas and Raman improvements, `python3 test/validate.py --all --max-workers 3`
passed 15,695 with 44 skips in `complete-cpu-6/20261230T165025Z-m486wr6v/`.
The separate no-library run passed 10,606 with 88 skips.
Compared all 2,853 CPU and 2,570 no-library records. Only the expected
seven assertions changed. The three new scalar calls reached the
oscillator entry three times and the body count rose from 139,652 to
139,655 in the local propagation group. All 495 Rust-group numerical
samples matched the preceding two CPU runs. All 88 skips were exercised
in the CPU, CUDA and four-thread configurations, split 66, 21 and one.
See `counts-callable-all.log`, `gatecheck-6.log`, `counts-six-absent.log`,
`gate-errors-cpu6.log`, `absent-v.log` and `absent-vincetti-exercised.tsv`.

### 2026-12-30 — QDHT function declarations in coverage

**Keep** the consolidated `check_matrix` in
[the Rust QDHT item](../../test/test_qdht_rust.jl).
The original `rust` group had one or two recorded visits each to
the declarations of `_qdht_mul!` and `_qdht_ldiv!` on real and complex
matrices. These are the four inline method headers on lines 88, 99,
110 and 121 of `src/NonlinearRHS.jl`. The revised group in
`plain-action/` had no separate LCOV rows for these headers.
The corresponding calls into Rust rose from two to 374 per real method
and from one to nine per complex method. All four methods exercised the
error check and returned successfully on valid dimensions. Each rejected
the wrong width under all three BLAS policies.

- Isolated the current matrix function and the policy loop on Julia
  1.12.6 with `--check-bounds=yes --depwarn=yes --compiled-modules=yes
  --inline=yes --code-coverage=user`. Used the checkout CPU library,
  seed 471 and the same 256 × 64 matrices for both runs. In one fresh
  process ran the stored calls. In another used `Base.invokelatest`
  only for calls to these four methods. Compared the implementation
  and library hashes before interpreting the counters.
- Both runs passed all 72 assertions. Each method reached its native
  call nine times, including three invalid widths and six successes.
  The dynamic calls added precisely nine visits to each of the four
  headers. All body counters matched. Keep the direct calls in the suite.
  The changed attribution on a function signature costs no tested
  operation. See `qdht-lines.jl`, `qdht-coverage-{stored,dynamic}.{info,log}`
  and `qdht-evidence-early.log`.

**Original coverage controls.** All 139 items completed on the
original test inputs and the common implementation. Verified the
completed groups preceding the interruption and reran the entire
examples group, then Rust. Compared with a combination of revised
groups in `seven-early.log` to identify the four header differences.
Keep this preliminary comparison separate from the final single-tree
results. The ordinary runner with no optional set inventory
also completed all 15 workers in `plain-action/`. It passed 15,325
with 45 skips before the callable, interface, Raman and overlap additions.
See `old-lines/`, `verify-1716.log` and `plain-all.log`.

**Updated physics control.** Julia 1.11.9 passed all 3,535 assertions
both with and without the test-set inventory. The two ordinary Julia
1.12.6 workers had the same assignments and totals of 1,884 and 1,651.
The only change across the 412 paths was nine to eleven assertions in
`Vincetti Model`. See `counts-seven-pair.log`, `plain-gap111/` and
`reports-gap111/`.

### 2026-12-30 — Standalone wheels on four Python versions

**Keep the interpreter and artifact checks.** Verified CPython 3.11.17,
3.12.15 and 3.13.16 against the [3.14.6 installed control](#2026-12-30--full-installed-suites)
on Linux x86_64. Each run used the same 143 source hashes and
`oracles-final30d`. Built one wheel directly from the checkout and
one from the source distribution for each interpreter. Used separate
installation environments for every wheel.

- Checked the interpreter archives and ten dependency wheels per
  environment. The 25 validation methods and eight collection methods
  agreed in identity and order on all three interpreters and 3.14.8.
  See `linux-wheel-inputs.json` and `matrix-inputs-all.log`. The wheel
  comparison itself used 3.14.6 for the fourth interpreter.
- Used `python python-native/tools/wheel_validation.py build --output "$run"`
  then `python python-native/tools/wheel_validation.py test --manifest "$run/build.json" --oracles "$out/oracles-final30d"`
  with the matching interpreter, a local wheel directory, pip indexes
  disabled and Cargo offline. The build produced
  `manylinux_2_28_x86_64` wheels. The 3.11 installation used NumPy
  2.4.6 and SciPy 1.17.1. The 3.12 and 3.13 installations used NumPy
  2.5.3 and SciPy 1.18.1. All three used pytest 9.1.1, h5py 3.16.0
  and CoolProp 8.0.0.
- Each direct build passed the same 39 output cases. Each source build
  passed the same 1,000 cases with no skips. Both installations on each
  interpreter passed all 17 examples with only the loopback interface.
  Verified the exact JUnit identities in order, all 32 hashed archive
  entries and the 28 installed package files per wheel. A byte change
  failed verification. Running the CPython 3.11 wheel check with 3.14.6
  also rejected the incompatible tag (`linux-311-built.log`).
- The first 3.11 test process was interrupted with status 143. Rebuilt
  both artifacts and repeated the entire check in a fresh directory.
  Only that second run contributes to the results. See
  `linux-311-checked-run2.log`, `linux-312-checked-run1.log`,
  `linux-313-checked-run1.log` and `linux-314-verify.log`.
- Compared all 1,499 source test lines, 11 direct-build lines and both
  example lists after excluding report destinations and timing summaries.
  Zero differences across interpreters. The 51 modal cases agreed
  exactly at the reported precision. The largest fixed and adaptive
  discrepancies were both 1.183 × 10⁻⁷ for the real vector PPT case.
  The largest plasma node error was 0.98717 times its bound. The smallest
  of 18 feature effects was 1.963 × 10⁻⁵. Retain the existing tolerances.
  See `matrix-check.py` and `matrix-transcript-all.log`.

### 2026-12-30 — Julia version and discovery controls

**Keep independent runner environments.** The Juliaup channel file
identified 1.10.14, 1.13.6 and 1.14.0-rc2 for the local reproduction
of the Linux workflow. Verified each archive against the size and
digest in Julia's release index and the digest in the versioned
checksum file. Used private copies, depots and manifests. The system
Julia installation and checkout environment were unchanged. See
`julia-channel-input.json`, `runtime-archives.py`, `runtime-unpack.log`,
`runtime-last.log` and `workflow-channel-*.sha256`.

- With TestItemRunner 1.1.5 and TestItems 1.0.0 each copy shared
  395 inputs, including the checkout CPU library, plus its own
  manifest. With the Linux workflow flags, Julia 1.10.14 and 1.13.6
  agreed with the 1.11.9 and 1.12.6 controls on all 14 physics items.
  There were 3,535 assertions across 412 item and child paths, with
  matching counts and no skips. See `channel-110-done.log` and
  `channel-113-sample.log`.
- In `channel-114/worker_preflight.log` the older runner's bundled
  parser failed to load on 1.14.0-rc2. It requested edition 1.13
  when switching parsers. The failure preceded all test bodies.
  Resolved TestItemRunner 1.3.2 with TestItems 1.1.0 in an isolated
  depot. Both satisfy the original compatibility bounds. Checked
  both package tree hashes against General and used
  `Pkg.PRESERVE_ALL` in the three project copies. No other dependency
  changed. Julia 1.13 recorded the same registry twice in the origin
  metadata. Checked all the entries after normalizing that field.
  See `runner-tree.jl`, `tree-resolve-114-first.log`,
  `tree-resolve-{110,113}-offline.log` and `trees-staged.log`.
- The first 1.14 resolution warned about registry access and used
  the downloaded registry. Disabling the Julia package server also
  suppressed compressed registry discovery on the first 1.10 and
  1.13 attempts. Retried with the registry visible, offline package
  selection and the existing index marked current for that session.

**Improve discovery before filtering.** My temporary package depot
inside the checkout caused 18 workers to reject the newer runner's
own declarations. The three physics workers had already passed.
See `complete-cpu-7-initial/20261230T180737Z-pazg3_s1/`. Moved
that private depot outside the checkout and checked all 123 file
digests (`registry-moved.log`). During the retry, three Rust-group
Julia workers listed a temporary `demo.jl` used by an independent
serial run. It disappeared before TestItemRunner read it. See
`complete-cpu-7/20261230T181519Z-jruuyajq/workers/rust_worker*.log`.
Neither attempt counts as a passing gate. The separate failures show
why discovery must start inside the listed directories. All 139
items and their includes passed an initial check for implicit package
bindings in `implicit-old.log`. Execution remains the decisive test.

**Reproduce the scheduler error.** Used a tiny package called
`Amalthea`, four items, three files in two roots, and eight assertions.
Before the change, TestItemRunner 1.3.2 reported eight passes under
`Amalthea`. The scheduler required `Package` and rejected the result.
The reporting path used the expected summary but yielded 13 rows,
missing eight expected identities and adding nine. TestItemRunner
1.1.5 used the expected summary and all 12 identities. A preliminary
worker with a shared summary and normalized filenames gave eight
passes and all 12 rows with each runner. See `runner-fixture.py`
and `compare-runners-{before,after}.log`. Retain the strict scheduler
check on exit status and totals. Check the revised discovery roots
separately.

### 2026-12-30 — Stable worker results across TestItemRunner versions

**Improve the Julia runners and the maintained manifest check.**
The [version and discovery controls](#2026-12-30--julia-version-and-discovery-controls)
exposed missed results and failures before test execution. Check both
[reporting](native-port/PLANS.md#stable-worker-results-across-testitemrunner-versions)
and [root selection](native-port/PLANS.md#discover-julia-tests-only-inside-the-maintained-roots).
The candidate copies in `roots-stage/test/` changed six files.

| File | Review and decision |
|---|---|
| `test/run_test_roots.jl` | Add one entry point for both runners. Require each directory to exist. Keep per-item isolation in TestItemRunner. Collect the results of all roots under one stable summary. |
| `test/runtests.jl` | Select the group inside the maintained roots. Retain the error on zero matches and the platform-specific setup. |
| `test/run_group_bucket.jl` | Use the same execution path in ordinary and reporting modes. Preserve exact tag, name and file matching. Pass selected identities to the inventory check. |
| `test/worker_inventory.jl` | Add traversal of each root in manifest order. Join directory components until a selected source is reached. Match the selected item exactly once. Preserve the remaining labels, occurrence and individual pass, skip and broken counts. Reject omitted data before creating the report. |
| `test/test_test_manifest.jl` | Add seven assertions in `Worker inventory`. Check flat and grouped results with duplicate names, mixed path separators and repeated nested labels. Check missing and repeated items, unknown paths, directory-level results and mismatched root counts. Leave the independent scheduler comparison in place. |
| `test/parallel_group_tests.py` | Correct the runner description. Keep both checks on the exit status and summary. A partially matched request generated a valid passing summary followed by an error. |

**Process checks.** In a separate two-root project, added malformed
Julia input and a second matching filename outside both roots.
Ran `roots-faults.py` with Julia 1.12.6 and TestItemRunner 1.1.5, then
Julia 1.14.0-rc2 and TestItemRunner 1.3.2. Both versions agreed on
all 22 process outcomes. The two `roots-fault-{112,114}/results.json`
files matched byte for byte.

- In ordinary and reporting modes, one exact item passed twice and
  four selected items passed eight assertions. The latter produced
  exactly 12 inventory rows. A conditional item produced one pass,
  one skip and one broken assertion on the expected paths.
- Both modes returned status 1 and wrote no report on a deliberate
  assertion failure, a partially matched request, a request outside
  the roots, a wrong tag, an empty list or a duplicate specification.
  The failed assertion reported exactly one pass and one failure.
- Serial physics yielded nine passes and two conditional assertions.
  An empty serial group failed. Copying the malformed declaration
  into the maintained test directory stopped both serial and bucket
  discovery on that file. All earlier commands had ignored the
  identical file outside the maintained directories.

**Sensitivity.** Ran `julia --startup-file=no --project "$out/inventory-faults.jl"`
on the candidate. Seven checks passed. The first version of my
root-count fixture removed a name. Even without the count check it
still threw on the pending items. Replaced that setup with an extra
root without selected items. The previous fixture accepted a truncated
zip. The revised fixture rejected it. See `roots-fixture-before/`.
All nine isolated faulty variants now fail assertions without test
errors. The other eight accepted a missing or repeated item, ignored
an unknown directory or a direct result, misclassified a skip, lost
a pass, merged repeated labels or shortened a slash-containing label.
See `inventory-faults.log` and `roots-candidate.log`.

### 2026-12-30 — Worker exit status and timing reports

**Improve three scheduler cases and add one positive control** in
`test/test_parallel_group_tests.py`. See the [design](native-port/PLANS.md#separate-worker-exit-status-and-assertion-summaries)
and [Julia process reproducer](#2026-12-30--stable-worker-results-across-testitemrunner-versions).

- `test_parallel_run_precompiles_worker_environment_before_fanout`
  now checks both assignments against immutable input, the two-worker
  configuration, CI flags and exactly one preflight before execution.
  Captured the mock output. My first log checker incorrectly expected
  the method name and `ok` on the same line while the mock printed 11
  lines. Corrected that check against the original run.
- `test_failed_worker_log_is_emitted_in_full_as_utf8` goes through the
  scheduler. A passing summary followed by exit 1 and a summary with
  one failed assertion followed by exit 0 must each fail the group
  with correct counts. Keep the entire Unicode diagnostic between the
  log markers. Retain the independent test for a cp1252 console.
- `test_failed_timing_probe_does_not_overwrite_manifest` previously
  used an empty log for both exit statuses. The nonzero exit now has
  a passing summary. A fault that ignored that exit overwrote the
  manifest in the first subtest, causing the other subtest to fail
  too. Use a separate directory and manifest per subtest. Check
  the failing item, status and unchanged data. See
  `scheduler-before-isolation/scheduler-fault-tools-timing-exit.log`.
- Add `test_timing_refresh_round_trips_exact_item_keys`. Rejection
  alone could pass if all updates were refused. Use a single worker,
  a private clock advancing by 2.875 and 1.125 seconds, two names
  containing spaces and a temporary manifest. Verify raw durations,
  the UTF-8 comment, stale-key removal, sorted output at 1.1 and 2.9
  seconds and exact readback. No live manifest was rewritten.

**Checks.** Ran `python -I -B test/test_parallel_group_tests.py -v`
on CPython 3.11.17, 3.12.15, 3.13.16 and 3.14.8. Each passed the
original 17 methods and all 18 revised methods. All existing identities
remained in order. The runner's Python code matched the previous syntax
tree after removing the module description. See `scheduler-roots-*.log`,
`scheduler-final-*.log` and `scheduler-live.log`.

The earlier fixtures caught two of eight changes to status checks,
assignment, worker options and log handling. The revised tests rejected
all eight. Each status fault failed exactly its own subtest and both
worker status cases rejected a missing log marker. The new timing success
case also caught seven faulty implementations. They skipped writing,
lost the header, retained an old key, rounded the returned measurements,
reversed the order, lost precision on disk or truncated item names.
All 15 controls failed assertions with zero test errors. See
`scheduler-faults.py` and `scheduler-faults-final.log`.

### 2026-12-30 — Release job fixture and reproducible omissions

**Improve** `ReleaseChecks.test_required_ci_cannot_pass_by_skipping_or_omitting_jobs`
and its shared `run_record` in [test_release.py](../../test/test_release.py).
The successful run, the negative examples and the expected job set all
came from `release.required_jobs()`. Deleting or renaming a required job
there previously removed the very example that could expose the change.

- Expanded [run_tests.yml](../../.github/workflows/run_tests.yml)
  independently. The `CI_JOBS` tuple contains five individual jobs,
  fourteen Julia jobs and sixteen standalone wheel jobs. Check membership
  including multiplicity, a clean successful report and a successful
  report with the optional publisher. Preserve the explicit job list
  used by the documentation fixtures. There is no new test dependency.
- Keep all 140 per-job outcome cases. Give the 35 omissions their
  own subtests and add a duplicate success with the optional job
  present. Require each rejection to identify the affected job.
  Each test gets fresh dictionaries. The old loop over a set could
  stop at the first omission in a different place on each run.
- The old method missed four of six faults. Dropping or renaming one
  job, accepting duplicate success and removing the job name from
  the diagnostic now produced 1, 1, 1 and 176 assertion failures.
  Accepting missing jobs produced 35 failures, up from one. Accepting
  skips still produced 35. No control raised a test error.
- All 24 methods passed with `python -I -B test/test_release.py -v`
  on CPython 3.11.17, 3.12.15, 3.13.16 and 3.14.8. The 176 subtest
  identities matched in order on all four and in fresh 3.14.5 processes
  with hash seeds 1 and 37. Those seeds changed the earlier order.
  These are local release-tool checks. They make no claim about a
  particular hosted run.

Evidence in `.rust_test_logs/test-audit-20261226/` includes
`release-names-final.log`, `release-probes.py`, `release-probes-*.log`,
`release-before-*.json`, `release-after-*.json`, `release-suite-*.log`
and `workflow-release.sha256`.

### 2026-12-30 — Final tooling order and coverage

**Retain all 155 methods and 714 subtests.** Repeated discovery in
the checkout and an isolated 639-file source copy after the
[scheduler](#2026-12-30--worker-exit-status-and-timing-reports) and
[release](#2026-12-30--release-job-fixture-and-reproducible-omissions)
changes. Compared each method and each subtest with multiplicity.
Normalized the temporary directory of the deliberate wrong-path
sample, keeping the filename. The 154 methods and 676 subtests at
the [earlier checkpoint](#2026-12-30--transported-test-counts) all
remain. Added one timing method, two worker subtests and 36 release
subtests.

- CPython 3.14.5 passed all methods and subtests with unittest and
  pytest. The XML has 155 case elements and a total of 869.
  Reversing all 155 methods preserved the working directory, import
  path and environment. Importing the 12 modules in either order
  leaked no paths. The first reverse check requested its input
  before I generated the new inventory. It stopped before running
  cases. Repeated it with the full inventory.
- CPython 3.11.17 passed all 155 methods in the isolated checkout.
  The nine direct script selections on 3.14.5 and 3.14.8 agreed
  on all 113 method identities. The wrapper job selects the
  remaining 42. Syntax and workflow checks passed on the live files.
- In the instrumented 3.14.5 interpreter, recorded 3,119 executed
  lines and 2,037 branch outcomes across 26 tooling files. The
  scheduler gained 20 lines and 23 outcomes, with its executable
  syntax unchanged. Every previous event from the 154-method
  checkpoint remained covered. The release fixture left those
  totals unchanged. Repeated the line comparison with the original
  122 methods. All 883 previously hit lines and 618 outcomes in
  eight unchanged modules remained covered. All 949 matched lines in
  nine edited modules remained covered. See the
  [earlier comparison](#2026-12-30--transported-test-counts) for the
  61 replaced lines. These figures exclude child interpreters.

Evidence in `.rust_test_logs/test-audit-20261226/` includes
`tools-jobs-proof.py`, `tools-jobs-proof.log`, `tooling-jobs.json`,
`pytest-tools-jobs.xml`, `tooling-reverse-jobs.log`, `paths-tooling-jobs-*.log`,
`surface-jobs.log`, `selectors-jobs/`, `bridge-311-tooling-jobs.log`,
`linux-314-*-jobs.log`, `coverage-tooling-jobs/` and `tool-lines-jobs.log`.

### 2026-12-30 — Combined wrapper selection and threaded callbacks

**Keep both workflow selections.** Read the direct scripts and the
combined Python invocation from the workflow. The nine script names
and three tooling modules in the integration job were disjoint.
Their union covered every tooling module. Matched each XML identity
to discovery. Repeated job steps count once in the register.

With `AMALTHEA_REQUIRE_INTEGRATION=1`, the checkout Julia project,
CPU library and CPython 3.14.5, the
[combined command](native-port/TESTING.md#5-commands) passed all
53 wrapper cases and 42 tooling methods. The summary included 86
successful subtests. Relative to `wrapper-ci-30q.xml`, the one
additional method checks a successful timing refresh. The two
additional subtests exercise inconsistent process status and output.
There were no skips, missing identities, errors or failed cases.

**Keep the four-thread callback run.** Repeated
`test_transmodal_julia_threading.jl` through `test/run_group_bucket.jl`
with `JULIA_NUM_THREADS=4`, group `sim_multimode` and one BLAS
and OpenMP thread. The previous and revised runners agree on seven
direct checks, four after forced garbage collection, four on the
sequential user closure and eight on independent plasma scratch.
All 23 passed.

`selected-jobs.py` checks `wrapper-ci-roots.xml`,
`tooling-jobs.json`, `selectors-jobs/`, `wrapper-final-list.log`
and `final-threads-roots-sets/` under
`.rust_test_logs/test-audit-20261226/`. See `selected-jobs.log`.

### 2026-12-30 — CPU gate with both test roots

**Accept the revised discovery and reporting path on the checkout.**
Ran `python3 test/validate.py --all --max-workers 3 --log-dir "$o/complete-cpu-8"`
with `AMALTHEA_TEST_REPORT_DIR="$PWD/$o/complete-cpu-8-sets"`.
Here `o=.rust_test_logs/test-audit-20261226`. Julia 1.12.6 used one
thread, with one BLAS and OpenMP thread. The wrapper ran `cargo build --release`
and checked the loaded CPU library path. Its SHA-256 was
`4bd31157d7a8797f643127b68637a4ef4cac998ee6a0550ecda4551264fc7aac`,
unchanged from the previous CPU runs.

- All ten commands passed. Cargo passed 103 unit, seven build-policy
  and one queue parent test. The child case marked ignored in ordinary
  discovery ran under that parent. The required HDF5 rerun passed
  eight checks with the Julia artifact library. Do not add those
  eight to the number of distinct Rust cases.
- The 21 Julia workers ran all 139 items and 2,715 nested sets.
  **15,704 passed, 44 skipped, zero broken.** Rust had 5,607 passes
  and 43 device skips. Multimode had 78 passes and one thread skip.
  Physics, propagation, interface, fields, I/O and examples had
  3,535, 88, 648, 618, 4,957 and 173 passes respectively.
- Compared every path and occurrence with `complete-cpu-6`. The
  only changes were two more [Vincetti checks](#2026-12-30--explicit-tube-overlap-warning)
  and seven [worker inventory checks](#2026-12-30--stable-worker-results-across-testitemrunner-versions)
  in one new nested set. The intervening serial run with the
  warning checks passed 15,697 and skipped 44. Its library-free
  counterpart passed 10,608 and skipped 88. See `serial-gap.log`
  and `counts-seven-end.log`. The two interrupted CPU attempts
  remain excluded.
- All three Rust-group workers changed the order of items while
  retaining their assignments. Compared the 495 measurements both
  by metric and as 312 original rows across the three workers, retaining
  the accepted/requested error pairs and effect/separation pairs.
  Their values and multiplicities matched exactly. The largest
  step, accepted and requested errors were 2.508e-6, 1.500e-5 and
  1.251e-5 rounded up. The [coarse N₂ case](#2026-12-29--envelope-resolution)
  has bounds of 5e-6 for the step and 2e-5 for both fields. Its
  eightfold resolution control gave 3.900e-8, 2.332e-7 and 1.945e-7.
  See `workers/rust_worker1.log` lines 441–446 and the
  [eight measured categories](#2026-12-30--final-cpu-and-thread-checks).

The run record is `complete-cpu-8/20261230T183826Z-5juwcx3l/summary.json`.
See `gatecheck-cpu8.log`, `gate-errors-cpu8.log`, `metric-pairs-cpu.log`
and `running-paths-e.log`. The 398 input receipts include 165 Julia
test and helper sources. After the isolated runner copies, only
`test/test_parallel_group_tests.py` and `test/test_release.py` changed
in those inputs. The latter changed during this gate. Neither file
is loaded by Julia or the scheduler. Verified the final modules in
the [tooling run](#2026-12-30--final-tooling-order-and-coverage).
See `workflow-{roots,tools,release}.sha256` and `final-inputs-pre-gpu.log`.

### 2026-12-30 — Five Julia versions and two runner versions

**Keep both roots and the shared result format.** Compared serial
metadata with `serial-before.tsv` and the Python scheduler in each
isolated project. All five found the same 139 unique combinations of
group, relative path and item. Each passed the manifest item with 432
assertions. Its 159 item and nested records preserve all 425 earlier
assertions and add seven [inventory checks](#2026-12-30--stable-worker-results-across-testitemrunner-versions).
The earlier six-check revision passed 431 on 1.10, 1.12, 1.13 and
1.14. All 398 project inputs matched their receipts before and after
selection. Only the resolved manifest differed between versions.

| Julia | TestItemRunner | TestItems | Physics report |
|---|---|---|---|
| 1.10.14 | 1.3.2 | 1.1.0 | `roots-110/` |
| 1.11.9 | 1.1.5 | 1.0.0 | `roots-111/` |
| 1.12.6 | 1.1.5 | 1.0.0 | `plain-roots/` and `complete-cpu-8-sets/` |
| 1.13.6 | 1.3.2 | 1.1.0 | `roots-113/` |
| 1.14.0-rc2 | 1.3.2 | 1.1.0 | `roots-114/` |

- Ran `python3 test/parallel_group_tests.py --group physics --max-workers 2 --ci`
  with Linux workflow flags locally. The assignments agreed, and all
  five ran 14 items and passed 3,535 assertions without skips. The
  ordinary 1.12.6 run had no optional inventory. Used its separate
  [CPU gate](#2026-12-30--cpu-gate-with-both-test-roots) to compare
  paths. All 412 matched in descriptions, occurrence, direct counts
  and outcomes, including methods with repeated nested names.
- On 1.10 through 1.13, LCOV omitted `test/test_simplefibre.jl`.
  On 1.14 it included all physics test files. The inventory reported
  eight constructor and six method assertions for `SimpleFibre` on
  every version. Retain the direct execution evidence for discovery.
- The successful release-candidate run used the newer compatible
  runner. The [older parser failure](#2026-12-30--julia-version-and-discovery-controls)
  remains documented. No project compatibility, system installation
  or checkout manifest changes were needed.

Evidence under `.rust_test_logs/test-audit-20261226/` includes
`root-selection-*.tsv`, `roots-manifest-*.log`, `parity-5.log`,
`roots-staged-confirm.log`, `roots-{110,111,114}-done.log`,
`roots-113-sample.log` and `roots-five.log`.

### 2026-12-30 — Required device and fallback verification

**Accept the final device, fallback and skip records.** Ran
`python3 test/validate.py --cuda --groups rust --max-workers 3` on
the host with the CUDA 13.3 toolkit and
`AMALTHEA_REQUIRE_CUDA_TESTS=1`. The required build and loaded path
matched the [previous device run](#2026-12-30--required-cuda-and-skip-reconciliation).
The SHA-256 was
`c5288593fc1762bd0a4d10369257297e4daadb27e9ec5934dbd569203af97bea`.
All ten commands passed, including the 111 direct Rust tests, the
queue child and the eight required HDF5 repeats.

- All 86 Rust-group Julia items and 532 nested sets ran. **8,771
  assertions passed, none skipped or broken.** Relative to the
  previous required build only the new inventory set with its seven
  assertions was added. The 66 items that had no device skip on CPU
  agreed across builds. In the other 20 items, 527 passes and 43
  device skips on CPU became 3,691 passes on the required GPU build.
- Checked the [same numerical bounds](#2026-12-30--required-cuda-and-skip-reconciliation).
  Maximum spatial plasma error was 1.334e-15 against 1e-10. Spatial
  Raman was at most 5.733e-7 against 1e-6. Omitting either component
  from the sum changed the response by at least 0.02314, against
  the sum's 1e-9 limit. The largest modal rotation and vibration
  errors were 5.463e-6 and 4.435e-5 against 2e-5 and 1e-4. Accepted
  retry errors stayed below 1.329e-7. The matched fourth-order
  interpolation error stayed below 2.001e-15.
- I first checked for exact repeats of every printed measurement.
  That comparison failed on 16 of 460 rows in the CUDA runs.
  Rechecked the worker assignments, column names and multiplicities.
  Matched each remaining row to its unique closest value in both
  directions, keeping field and control pairs together. Of 701
  measurements, 680 were identical. Five step, five accepted-field,
  five requested-position and six control separation values differed.
  The largest absolute change in these relative measures was
  3.278e-18 rounded up. The same comparison found no changes in
  the CPU runs. These are repeatability observations. The individual
  reference checks above establish acceptance. No limits changed.
- Ran `python3 test/run_full_gate.py --max-workers 3` in the
  isolated 397-file copy with native downloads disabled and the
  release library absent before and after. All 21 workers and 139
  items finished. The 2,571 item and nested paths gave **10,615
  passes, 88 skips and zero broken**. Relative to `absent-gap` only
  the inventory set was added. One worker had 30 skips and no passes.
  Its text summary has no pass column.
- Checked every skip by path and occurrence. Of 88 without a
  library, 66 ran on CPU, 21 on CUDA and one with four Julia
  threads. Direct assertions accounted for 55 and child sets for
  33. The [CPU run](#2026-12-30--cpu-gate-with-both-test-roots)
  skipped 43 device paths and one thread path. All were exercised.
  A single missing-library skip can cover multiple device paths.
- Rebuilt in `amalthea/` with
  `CARGO_NET_OFFLINE=true RUSTFLAGS="" AMALTHEA_CUDA_BUILD=off cargo build --release --locked`.
  The original CPU hash and all 398 checkout input hashes matched.

See `.rust_test_logs/test-audit-20261226/` and
`final-cuda-roots/20261230T192943Z-sps_z47d/summary.json`,
`gatecheck-{cuda8,8}.log`, `gate-errors-gpu.log`,
`cuda-fields-roots.log`, `metric-pairs-both.log`,
`verify-metric-changes.log`, `final-cuda-roots-pair-changes.json`,
`absent-roots.log`, `absent-roots-verified.log`,
`absent-roots-exercised.tsv`, `restore-cpu-roots.log` and
`workflow-release-restored.log`.

### 2026-12-30 — Independent mixture propagation setups

**Improve** `test/test_mixtures.jl`, item `Mixtures`, set
`propagation`. A scan of the local workflow logs found a method
overwrite even on passing runs. Confirmed exactly the same
`aeff(Any)` diagnostic at lines 47 and 61 in six earlier workflow
runs, the CPU gate and the run without a library. Reusing `m` for
the second setup also changed the retained callback of the first
transform. The first solve had already finished and both radii were
equal, so this did not demonstrate a wrong field in that run.

- Give each call to `propagate` its own mode, effective area closure,
  input, operator, transform, statistics and output. Preserve the
  original pressure inversion and the shared grid. Match both density
  histories to their own accepted steps, including the value in each
  species row. Compare the full in-band field at each of the 201
  requested positions. The maximum relative error bound of 1e-8
  implies the previous combined norm bound.
- Keep the launch, grid and evolution checks. A zero-Kerr solve at
  the same pressure and launch distinguishes a nonlinear response
  from ordinary linear propagation. The observed final relative change
  was 1.377188034805288 to 1.377188034805290 against a floor of 1e-6.
  Single and split fields matched exactly at every save.
- Ran the item under workflow flags on Julia 1.12.6 and 1.13.6 and
  on 1.12.6 without the library. Each passed **2,316** assertions
  with no skips, broken tests or overwrite. Matched 1,362 other
  item and nested paths, including all 2,304 refractive index checks.
  Only the propagation count changed, from four to twelve.
- Ran ten isolated controls with TestItemRunner. Both originals
  passed. The previous test accepted a 2e-8 perturbation at save 101,
  zeroed Kerr coefficients and a zero substituted for one species
  density at one step. The revised test rejected each at the intended
  assertion with no test errors. A second setup at double radius
  changed the old retained area from 2.5302e-10 to 1.0121e-9.
  The new callbacks retained their individual areas.

The [design](native-port/PLANS.md#independent-propagation-setups-for-equal-density-mixtures)
and local `.rust_test_logs/test-audit-20261226/` evidence include
`mix-{112,113,absent}.log`, their set reports, `mix-probe.log`,
`mix-faults.{py,jl}`, `mix-evidence.log`, `mix-verified.log` and
`workflow-mix-live.log`. Hash checks covered the 398 workflow inputs,
397 without the library. The only Julia source difference from
`workflow-release` is this test file.

### 2026-12-30 — Mirror and spectral phase warnings

**Keep** the tabulated mirror inputs in `test/test_fields.jl`.
The test passes the reflection count in the documented position.
The overload at [Fields.jl line 846](../../src/Fields.jl#L846)
then passes the generated transfer function before the count. The
deprecated overload forwards to the current method and warns. Calling
the transfer function directly in this test would lose coverage of the
public table interface. Track the [internal call](BACKLOG.md#tabulated-mirror-deprecation)
separately.

- Used the test's 256-point tables, −50 fs² per reflection, 800 nm
  carrier and 600–1,000 nm window. In fresh processes on Julia 1.12.6
  and 1.13.6, `--depwarn=yes` identified the same caller on each of
  four calls through a fresh logger. The public count-first overload
  with a precomputed transfer function emitted no warning. Both
  returned exactly the same complex field and preserved the input.
- With one, three, seven and ten reflections, the field changed by
  over 1% in norm. Divided out the incident field, then measured the
  second phase difference at offsets of ±6e13 rad/s. The curvature
  cancels the arbitrary phase and delay. Recovered the signed total
  dispersion to within 2.885e-9 relative against 1e-5. Both runs
  passed 30 checks each. This is a compatibility finding.
- **Keep** the four deliberate calls to `Processing.getφ`.
  `test_spectral_phase_api.jl` covers array, grid and selected-output
  forwarding on a short phase ramp. `test_processing_math.jl`
  also covers a delay of 13.4 across negative and positive frequencies
  that crosses multiple phase branches. This exercises alias agreement
  with a wrapped analytic chirp. The old spelling remains deprecated.
  No warnings were filtered in the suites.

See [warning classification](native-port/PLANS.md#classify-warnings-from-the-final-julia-runs)
and `.rust_test_logs/test-audit-20261226/` files `mirror-check.jl`,
`mirror-check-{112,113}.log`, `check-mirror.log`,
`warnings-previous.tsv` and `warnings-roots-serial.tsv`. Verified
398 inputs before and after each mirror check. The earlier serial
run with both test roots passed 15,704 assertions with 44 skips,
matching the parallel gate, including the old mixture warning.
See `final-inputs-serial-roots.log`.

### 2026-12-30 — Julia coverage transfers across groups

**Keep the revised controls and the explicit overlap case.** Compared
each complete intermediate suite to the [original coverage control](#2026-12-30--qdht-function-declarations-in-coverage).
Ran all eight groups locally with Julia 1.12.6 and Linux workflow
flags, without requesting TOML reports. Compared the 139 selected
identities per suite, the 15 worker assignments and the output totals.
The 32 Julia implementation files under `src/` and `ext/` and the
CPU library were byte-identical. Both runs predate the [mixture setup
change](#2026-12-30--independent-mixture-propagation-setups).

| Local workflow run | Pass | Skip | Of 6,388 original lines | New line hits |
|---|---:|---:|---:|---:|
| `plain-vincetti` | 15,665 | 45 | 6,383 | 56 |
| `plain-gap` | 15,667 | 45 | 6,384 | 56 |

- Only the physics worker gained two assertions between these runs.
  The [negative gap warning](#2026-12-30--explicit-tube-overlap-warning)
  at `src/Antiresonant.jl` line 360 moved from an incidental
  `sim_interface` hit to the direct `physics` check. The revised
  worker logged no unhandled overlap warning.
- Traced every line no longer observed in its former group. In
  `plain-gap`, 91 group and line pairs changed across 54 distinct
  lines. Another group exercised 87 of the pairs. The four remaining
  records were the [QDHT declarations](#2026-12-30--qdht-function-declarations-in-coverage).
  Confirmed 374 calls per real method and nine per complex method.
  The stored and dynamic controls each passed 72 checks and isolated
  the four missing declaration counters. Both LCOV readers agreed.
- In particular, `src/Fields.jl` line 362 moved from `fields` to
  `examples`. The old Gaussian overlap fixture appended noise fields
  that its assertions never used. The seeded GNLSE example actually
  uses the default constructor. The [noise cases](#2026-12-26--fields-noise-and-processing)
  independently test photon energies and seeds. `src/Scans.jl`
  lines 168 and 175 moved to `io`. The [argument tests](../../test/test_scans.jl#L29)
  exercise the default argument reader and restore `ARGS`.
- Ran the old and new mixture items separately with workflow flags.
  Julia 1.12.6 retained all 971 source lines and reported 977.
  Julia 1.13.6 retained all 976 and reported 978. Both reached the
  zero-response loop end and the exact step endpoint. The extra
  four finalizer lines on 1.12.6 depend on collection timing.
  In the complete worker containing the case, all 1,826 and 1,829
  former lines were retained respectively. Its additional 86 and 87
  hits include cold PPT rate calculation after the group order
  changed. Use the isolated comparison for the fixture itself.

Evidence under `.rust_test_logs/test-audit-20261226/` includes
`before-mix-{vincetti,gap}.log`, `jl-{six,seven}-full.log`,
`transfers-{six,seven}.tsv`, `qdht-final.log`, `mix-before-{112,113}.log`,
`mix-original.log` and `mix-io-coverage.log`. Line counts establish
reach. The linked item reviews and negative controls check behavior.

### 2026-12-30 — Final mixture and discovery checks on five Julia versions

**Accept** the independent mixture fixture and unchanged inventory
on Julia 1.10.14, 1.11.9, 1.12.6, 1.13.6 and 1.14.0-rc2. Used the
same [runner versions](#2026-12-30--five-julia-versions-and-two-runner-versions)
as the earlier physics checks. Rechecked each isolated project against
the 398 inputs of `workflow-mix`. Only the resolved manifests differed.

- Matched the full list of 139 serial identities and scheduler
  selections on all five versions. Repeated the manifest item through
  the bucket runner. Each passed 432 assertions in the same 159 paths.
- Repeated `test_mixtures.jl` with Linux workflow flags on each
  version. The 1,363 item and nested records agreed on all 2,316
  passes, with no skips or broken assertions. No `aeff` redefinition
  remained. Across 201 saves the maximum field difference was zero.
  The zero-Kerr control changed the final field by 1.377188 relative
  on every version.
- On 1.12.6, ran `python3 test/run_full_gate.py --max-workers 3`
  with native downloads disabled in the copy missing only the library.
  Confirmed 397 matching files and an absent library before and after.
  The 21 workers completed 139 items. **10,623 passed, 88 skipped,
  zero broken**. All 2,571 paths and occurrence numbers matched
  `absent-roots`. Only the propagation set changed from four to
  twelve direct passes. The five Julia warnings were the three
  intentional queue failures and two forced overwrites. No device
  request reached the absent library.

See `.rust_test_logs/test-audit-20261226/mix-five.log`,
`mix-parity.log`, `mix-verified-extra.log`, `mix-inputs-after-fallback.log`,
`mix-selection-*.tsv`, `mix-manifest-*.log`, `mix-{110,111,112,113,114}.log`,
`absent-mix.log`, `absent-mix-run.log`, `warnings-check-fallback.tsv`
and `native-check-fallback.log`.

### 2026-12-30 — Final CPU gate and individual skip checks

**Accept** the current CPU results and the corresponding alternate
runs. With `o=.rust_test_logs/test-audit-20261226`, ran
`AMALTHEA_TEST_REPORT_DIR="$PWD/$o/complete-cpu-9-sets" python3 test/validate.py --all --max-workers 3 --log-dir "$o/complete-cpu-9"`.
The host wrapper recorded the checkout and rebuilt the release library.
The CPU SHA-256 still matched the [preceding gate](#2026-12-30--cpu-gate-with-both-test-roots).
All ten commands succeeded. Cargo passed 111 direct tests and the
queue subprocess ran through its parent. The eight required HDF5
repeats used the standalone library.

| Julia group | Pass | Skip |
|---|---:|---:|
| Physics | 3,535 | 0 |
| Rust | 5,607 | 43 |
| Interface | 648 | 0 |
| Multimode | 78 | 1 |
| Propagation | 88 | 0 |
| I/O | 4,965 | 0 |
| Fields | 618 | 0 |
| Examples | 173 | 0 |
| **Total** | **15,712** | **44** |

- Reconciled all 21 workers, 139 items and 2,854 item and nested
  records with the previous gate. Zero broken. The only count change
  was eight additional mixture assertions. The field error remained
  zero and the relative Kerr effect was 1.377188. The same 312
  groups of numerical observations in the Rust workers matched on
  all 495 values, including accepted and interpolated field pairs.
  The [individual acceptance checks](#2026-12-30--cpu-gate-with-both-test-roots)
  continue to apply.
- Verified that the [required CUDA run](#2026-12-30--required-device-and-fallback-verification)
  had the same Rust and Julia native selections. All 43 CPU device
  skips ran there. The remaining skip ran with [four Julia threads](#2026-12-30--combined-wrapper-selection-and-threaded-callbacks).
  Reconciled all 88 skips in the [final fallback suite](#2026-12-30--final-mixture-and-discovery-checks-on-five-julia-versions)
  by occurrence. CPU exercised 36 directly and 30 through child sets,
  CUDA exercised 18 directly and three through children, and four
  threads exercised one directly. None unmatched.
- Classified the diagnostics separately from skips. The CPU logs
  contained the three intentional queue failures, two forced
  overwrites, four out-of-scope modal warnings and the optional GPU
  dispatch probe. Each of 42 requests for a CUDA stepper printed the
  expected CPU-build refusal. The required build recorded 135
  requests and no CPU-build refusals. Its four invalid free-space
  setups match the missing real input and zero width on both grids.
  [Each failure](../../test/cuda_spatial.jl#L71) leaves the prior
  working setup intact. Each native build rejected the deliberate
  [four-slice field with five distances](../../test/test_scan_native_write.jl#L82).
  No worker redefined a method.

The evidence includes
`complete-cpu-9/20261230T200508Z-1luw8yco/summary.json`,
`gatecheck-9.log`, `gate-errors-cpu9.log`, `verify-metric-mix.log`,
`absent-mix-verified.log`, `absent-mix-exercised.tsv`,
`warnings-nine.tsv` and `native-messages-nine.tsv`.

### 2026-12-30 — Physics worker signal during local verification

**Reject the interrupted run.** In `plain-mix` the scheduler
correctly failed physics worker 0 on exit code −11. No failed
assertion, summary or coverage file was emitted by that worker.
Do not credit any of its seven items. Worker 1 passed 1,651 checks.
All 398 inputs matched at entry and after I/O and physics, including
the CPU library.

I started a separate scan argument diagnostic with the same writable
first Julia depot as the local Linux workflow simulation. The two
processes used different package search paths. On Julia 1.12.6 the
physics log opened at 20:52:58 UTC. The diagnostic began at 20:53:08
and precompiled Amalthea. The replacement package image
`WyCx7_PAYuY.so` had a modification time of 20:56:15.191 when
inspected at 20:59 UTC. The last worker log write was 20:56:15.342.
A subsequent preflight changed the image again.

- The host recorded SIGSEGV for PID 201003 at 20:56:15. The core
  identifies the worker by command, checkout and coverage path.
  Julia was recording an exception backtrace in `libunwind` at
  `dwarf_readu32`. The throw came through `to_index` with an
  `ArgumentError` for indexing by `nothing`. The prior package image
  was marked deleted. The debugger warned about the replacement
  library, so names resolved through that image are unreliable.
  The release library remained mapped at the expected path.
- The timing and deleted mapping make my shared cache a plausible
  contributor. They cannot establish the cause. The
  [earlier VUV signal](#2026-12-30--tracking-zero-dispersion-near-vacuum)
  reached the same unwinder function during a different exception.
  Neither crash establishes a failed numerical assertion.
- Keep the physics selection and failure handling. Repeat the exact
  assignment and the full eight groups independently with separate
  copies and writable depots. Check the compiled files across each
  group. Follow the [concurrent run guidance](native-port/TESTING.md#5-commands).

The host core remained in the protected system store. Its SHA-256
and those of the library, test, unwinder and runtime are recorded in
`.rust_test_logs/test-audit-20261226/physics-signal-sha256.log`.
See `physics-signal-summary.log`, `physics-frames.log`, `physics-lazy.log`,
`signal-initial.log`, `plain-mix/physics*` and
`scan-mix-112-current/plain.log`.

### 2026-12-30 — Isolated physics worker and empty mode

**Keep the mode reconstruction checks.** The
[failed assignment](#2026-12-30--physics-worker-signal-during-local-verification)
was repeated in a fresh checkout and private depot on Julia 1.12.6.
The local Linux invocation
`python3 test/parallel_group_tests.py --group physics --max-workers 2 --ci`
passed 1,884 and 1,651 assertions in the same 14 items. Both workers
exited zero. No skips. All 398 inputs passed three hash checks.
The preflight loaded the intended package and CPU library.
Both Julia cache files retained their inode, size and SHA-256.
The `.ji` modification time changed. The `.so` time stayed fixed.

The two earlier runs and this repeat have different startup log order.
After normalizing durations and temporary paths, the last 40 lines of
the failed worker matched a unique location in each earlier log. The
last 49 matched in this repeat. In each success the next message was
the start of a propagation that finished in 22 steps.

In a separate diagnostic process I used the
[one- and two-mode setup](../../test/test_modes.jl#L229).
A temporary method recorded calls to `Base.to_index(::Nothing)`
and delegated to the original method. No change to the package or
test worker was needed.

- Both solves passed all 16 checks together. Each produced 201 field
  saves and 22 statistics records. The excited field was nonzero
  with finite pulse widths. The second mode was identically zero.
  Both widths there were `NaN` at every step.
- One mode gave no index events. Two modes gave 22 events, the first
  before the second propagation start message. The trace matched
  [width statistics](../../src/Stats.jl#L187) and the
  [missing left crossing](../../src/Maths.jl#L182) for a zero pulse.
  This path catches the error and returns undefined widths.
  A handled exception of that kind is consistent with successful
  mode reconstruction. It cannot identify the missing core frames.
  Do not turn the internal exception or its frequency into an
  assertion on the public API.

See `.rust_test_logs/test-audit-20261226/private-physics/`,
`private-physics-verified.log`, `signal-repeat.log`, `physics-index.jl`,
`private-control/trace.log`, `trace-verified.log` and `private-confirm.log`.

### 2026-12-30 — Replacing a compiled Julia package in one depot

**Isolate concurrent checks.** I reproduced the package replacement
in ten sequential Julia 1.12.6 processes. All used one new first
depot, the same project and Linux workflow compilation flags.
No workers overlapped in that depot. Checked all 398 inputs after
each process. All exited successfully. This experiment demonstrates
cache replacement. It does not establish the cause of the
[physics signal](#2026-12-30--physics-worker-signal-during-local-verification).

| Sequential operation | Compiled Amalthea object | Result |
|---|---|---|
| Preload, scan worker, [mode diagnostic](#2026-12-30--isolated-physics-worker-and-empty-mode), scan repeat | Inode 3837452 | Same cache files and hashes |
| Add the argument hook, then restrict `JULIA_LOAD_PATH` | Inode 3837452 | Reused |
| Change only the remaining `JULIA_DEPOT_PATH` lookup | Inode 3837481 | Recompiled at the same path |
| Add the diagnostic's startup and backend settings | Inode 3837481 | Reused |
| Restore the workflow environment, then repeat it | Inode 3832975 | Recompiled once, then reused |

Both replacements followed a logged rejection for an incompatible
loaded copy of `Printf`. The original search loaded `3FQLY_7Xo7v.so`
from a local package depot. The other loaded `3FQLY_6MUDa.so` from
the runtime. They have distinct hashes. The original physics core
also mapped the first of these. This explains how a diagnostic can
replace the package while every file in the project stays the same.
All eight invocations of the argument item passed 32 checks each.

See `.rust_test_logs/test-audit-20261226/private-control.sh`,
`private-control/`, `depot-final.log` and `physics-libraries.log`.
Only selected library mappings and the signal identification were
retained from this additional host inspection.

### 2026-12-30 — Full workflow comparisons across runner revisions

**Keep the discovery and reporting changes.** These intermediate
runs predate the [mixture repair](#2026-12-30--independent-mixture-propagation-setups).
All four completed eight groups, 15 workers and 139 items with
Linux workflow settings locally. The runner here is TestItemRunner.

| Snapshot | Julia | Runner | Pass | Skip | Item and child records |
|---|---|---|---:|---:|---:|
| `channel-113` | 1.13.6 | 1.1.5 | 15,667 | 45 | 2,849 |
| `tree-113` | 1.13.6 | 1.3.2 | 15,673 | 45 | 2,850 |
| `roots-113` | 1.13.6 | 1.3.2 | 15,674 | 45 | 2,850 |
| `plain-roots` | 1.12.6 | 1.1.5 | 15,674 | 45 | Reporting off |

- On 1.13.6 all item paths, occurrences and direct counts agreed
  after accounting for the [inventory checks](#2026-12-30--five-julia-versions-and-two-runner-versions).
  All three ran the same 6,443 lines in the same 32 implementation
  files with an identical release library. Group-specific differences
  were confined to three lines in the
  [PPT handle finalizer](../../src/Ionisation.jl#L54) and seven in
  [progress formatting](../../src/RK45.jl#L146). Keep the direct
  [duration checks](../../test/test_rk45.jl#L78).
- The 1.12.6 ordinary run agreed with `roots-113` on all assignments
  and totals. Against the original 1.12.6 suite, 6,384 of 6,388
  implementation lines remained and 56 appeared. Of 88 group
  and line pairs that lost a hit, 84 ran in another group.
  Both readers matched. Rechecked the four remaining
  [QDHT declarations](#2026-12-30--qdht-function-declarations-in-coverage).
  The methods still executed 374 times each for real data and nine
  times each for complex data.
- Classified all 11 Julia warnings per run, including exactly one
  earlier `aeff` overwrite. Verified the 42 device requests and
  CPU-build rejections, invalid scan dimension control and legacy
  field comparison in each. No item was credited from a partial run.

Local evidence under `.rust_test_logs/test-audit-20261226/` includes
`before-mix-{channel-113,tree-113,roots-113,roots}.log`,
`julia113-roots.log`, `julia113-cover-roots-113.tsv`,
`jl-roots-full.log`, `transfers-roots.log`, `qdht-roots-final.log`,
`item-evidence-roots.log`, `warnings-pre-mixture.tsv` and
`diagnostics-pre-mixture.tsv`.

### 2026-12-30 — Scan argument ownership without a file hit

**Keep** [Scan argument ownership](../../test/test_scan_arguments.jl).
It catches aliasing even when the arguments' contents compare equal.
Its `finally` block restored the same process argument vector and
values on success and on the failed assertion.

- Selected only this item through the I/O bucket under the Linux
  workflow flags, with `--range 9:11` as the process arguments.
  Verified at process entry and exit using a separate `-L` hook.
  Ran with and without the optional TOML inventory on Julia 1.12.6
  with TestItemRunner 1.1.5 and 1.13.6 with TestItemRunner 1.3.2.
- Each original passed 32 checks and exited zero. In disposable
  copies the sole change was to return `ARGS` instead of
  [the copy](../../src/Scans.jl#L175). Each altered run had 31
  passes, exactly one failure at `Scans._scan_default_args(context) !== ARGS`,
  no errors or broken assertions and exit code 1. No successful
  inventory was produced on failure.
- LCOV omitted the test file in every run. It counted 20 hits on
  `src/Scans.jl` line 168 and nine on line 175 each time.
  Do not remove an item on the basis of a missing file counter.
- One earlier diagnostic [shared a depot](#2026-12-30--physics-worker-signal-during-local-verification).
  Repeated all eight controls with four independent checkouts and
  four private caches. The first four retry invocations on 1.13.6
  omitted the package source directory for TestItemRunner and
  stopped at import. Excluded all four. Restored only that dependency
  lookup after the new first depot. Confirmed the runner version,
  loaded package and all 398 inputs for every accepted execution.
  Both series agreed on all eight statuses and hit counts.

See `.rust_test_logs/test-audit-20261226/scan-checked.log`,
`scan-private-112-*`, `scan-private-113-*` (import failures),
`scan-recovery-113-*`, `scan-private-final.log`,
`independent-scan-checksums.log`, `scan-recovery-checked.log` and
`scan-isolation-final.log`.

### 2026-12-30 — Published case register and nested result checks

**Accept the [register](#review-register).** Regenerated the eight
tables from the reviewed sources, inventory reports, example logs and
numerical decisions. Matched their bytes to a separate export and
checked all 2,153 review references against 93 unique headings.
Verified the 127 transfers, including all 103 retired names and the
split case. No retired name lacks a destination.

- The final source scan found 139 Julia items in 120 files, 112 Rust
  cases in 18 files and 407 Python definitions in 45 files. Python
  contributes 1,208 runnable identities after parameter expansion.
  Confirmed the 714 subtests under their parent methods. Kept the
  six documentation examples and 23 Julia helper sources separate.
- Rechecked the [delegated assertions](#2026-12-30--assertions-in-shared-helpers).
  The additional tooling method has local assertions. The delegated
  work still covers 62 Julia items, four Rust tests and 19 Python
  definitions accounting for 108 cases. The broad-exception scan
  identified the same initialization guard and three specific
  pytest outcome classes. The four skip sites and the nonempty
  callback assertion retain the same justification.
- Independently read 46 TOML files from CPU, CUDA, threaded and
  missing-library runs. Recovered the exact source, item, nested
  paths, occurrence numbers and directly owned assertions. Verified
  that joining child descriptions introduced no collisions across
  2,792 rows. Subtracting child counts from each item's totals also
  reproduced its direct results in every configuration.

See `.rust_test_logs/test-audit-20261226/register-run.log`,
`reconcile-final.log`, `register-cross-final.log`, `definitions-final.log`,
`assertions-final.log`, `shared-final.log` and `tree-registered.log`.

### 2026-12-30 — Independent serial run on the reviewed inputs

**Accept the serial execution check.** On Julia 1.12.6 I ran
`LUNA_TEST_GROUP=All julia --startup-file=no --project test/runtests.jl`
in the isolated `workflow-mix` copy. All 398 inputs matched the
checkout before selection and at the end, including 165 Julia test
and helper sources. The selected identities agreed with the original
139 and with the Python scheduler. No TOML report was requested.

- The single process ran in 84 minutes 54 seconds. Its summary matched
  the [parallel gate](#2026-12-30--final-cpu-gate-and-individual-skip-checks)
  at 15,712 passes and 44 conditional checks. The status was zero.
  Classified all six Julia warnings. The deliberate queue failures
  appeared at indices 2, 3 and 16. There were two forced overwrites
  and one optional device probe. No method was redefined.
- The split gas field error was zero with a relative Kerr effect
  of 1.377188. The scalar ADK effect was 0.259338. Maximum relative
  scalar and vector differences were 6.14e-13 or less at zero degrees
  and 8.66e-13 or less at 45 degrees, below the 1e-6 bound.
- All 312 labelled native observations were present. The CPU workers
  used four Julia threads each and FFTW reported 16. The serial
  suite used one for each. Of 495 values, 288 matched exactly as
  a multiset within each metric. Compare the two thread settings
  [separately](native-port/PLANS.md#compare-numerical-observations-across-execution-modes).
  The numerical assertions in the individual cases remain decisive.

Evidence includes `.rust_test_logs/test-audit-20261226/serial-mix.log`,
`mix-final-inputs.log`, `warnings-serial-new.tsv`,
`native-serial-new.tsv`, `serial-cross.log` and `thread-initial.log`.

### 2026-12-30 — Final local workflow run on Julia 1.13.6

**Accept the final setup with TestItemRunner 1.3.2 and TestItems
1.1.0.** Rechecked 398 inputs around the local eight-group workflow
with optional reports enabled. Only the resolved manifest differed
from the 1.12.6 workflow copy. The 15 workers ran all 139 items
and returned **15,682 passes and 45 skips, zero broken**. Reconciled
all 2,850 item and nested records by description, occurrence and
direct counts. The CI setting replaces the four local process queue
sets and their 30 passes with one skip. All four ran in the
[local CPU gate](#2026-12-30--final-cpu-gate-and-individual-skip-checks).

- The [three earlier revisions](#2026-12-30--full-workflow-comparisons-across-runner-revisions)
  and this one reported exactly the same set of 6,443 implementation
  lines. Against `roots-113`, seven progress formatting lines
  disappeared from the interface group and still ran elsewhere.
  The I/O group gained 87 lines, including 73 in `Ionisation.jl`
  and 12 in `Maths.jl`. The group now ran first. The two additional
  [isolated mixture hits](#2026-12-30--julia-coverage-transfers-across-groups)
  were the end of the nonlinear loop and the exact step endpoint.
- The only count change was eight new mixture assertions. All
  201 fields agreed and the zero-Kerr effect was 1.377188. Scalar
  ADK changed the spectrum by 0.259338. The largest scalar and
  vector relative error was below 1.51e-12. The former `aeff`
  warning disappeared. Verified all ten other warnings and native
  rejection controls against the cases that emitted them.
- Retained all 312 labelled native observations with 495 values.
  Between `roots-113` and this run, 384 values matched exactly by
  metric. All 82 accepted and interpolated pairs could be matched
  one-to-one within 4.59e-14 absolute. The largest difference in
  sorted step errors was below 7.77e-19. Repeating that comparison
  against the other two revisions gave a maximum pair difference
  below 3.21e-13 and step difference below 3.40e-18. These checks
  describe the distributions. Acceptance uses the individual tests.

See `.rust_test_logs/test-audit-20261226/all-mix-113/`,
`mix-113-final.log`, `julia113-final.log`,
`julia113-cover-all-mix-113.tsv`, `warnings-113-new.tsv`,
`native-113-new.tsv`, `mix-113-cross.log` and `runtime-113-check.log`.

### 2026-12-30 — Scheduler failures and worker budgets

**Improve** two methods in `test/test_parallel_group_tests.py`.
In the [interrupted physics run](#2026-12-30--physics-worker-signal-during-local-verification),
worker zero exited with signal 11 and no summary. Its sibling
reported 1,651/1,651. The scheduler correctly failed the group and
printed the failed log. The previous single-worker fixture could
miss a regression in this behavior.

- `test_failed_worker_log_is_emitted_in_full_as_utf8` checks
  three outcomes with a successful sibling and another group.
  Retain the nonzero exit after a passing summary and a failed
  assertion with exit zero. Add a signal with no summary. Require
  the complete UTF-8 diagnostic inside the single failure block,
  an independent success for the other group and the exact counts
  reported by workers. A missing summary adds no counts.
- `test_default_local_batches_do_not_oversubscribe_reference_budget`
  previously passed with two empty test roots. Exercise the actual
  command, manifest, timing estimates and item assignments in a
  temporary log directory. Intercept the launch. Require each
  group once, exact item multiplicities, nonempty buckets, a
  concurrent batch and the per-group and total budgets. The live
  plan assigned all 139 items once, in batches of 10, 10, 10 and
  9 workers. Keep the timing data and scheduler policy unchanged.

**Verification.** Changed one condition at a time in memory.
The original suite detected three of eight worker faults. It missed
clearing the first failure, propagating it to another group, ignoring
a missing summary, inventing a count and printing a successful
sibling as a failure. The old budget check missed all ten changes
to limits, assignments, batching and discovery. The revised tests
rejected all 18 by assertion and passed both unmodified controls.
The trial copies without the group list or test roots failed setup
and were excluded. Both empty roots existed for the discovery control.

See `.rust_test_logs/test-audit-20261226/` under `plain-mix/physics.log`,
`sibling-{before,new,current}.log`, `budget-{before,new,current}.log`
and `budget-pass.log`. See the [full tooling checks](#2026-12-30--tooling-verification-with-sibling-workers).

### 2026-12-30 — Tooling verification with sibling workers

**Retain the 155 methods and all 714 previous subtests.** Added
the [signal case](#2026-12-30--scheduler-failures-and-worker-budgets)
for a total of 715. Checked all earlier identities and multiplicities
against the checkout and an isolated 639-file copy. Only the two
scheduler test bodies changed among the runnable Python sources.

- CPython 3.14.5 passed all methods and subtests with unittest and
  pytest. The XML contains 155 method records with a total of 870.
  All 155 also passed in reverse with no changes to the working
  directory, import path or environment. The 12 modules left the
  path intact on import in either order.
- CPython 3.11.17 passed all 155 methods. All 18 scheduler cases
  passed on 3.11.17, 3.12.15, 3.13.16 and 3.14.8. The nine direct
  script selections passed the same 113 methods on 3.14.5 and
  3.14.8. The [combined command](native-port/TESTING.md#5-commands)
  on 3.14.5 with required Julia integration passed the other 42
  methods and all 53 wrapper cases with 87 subtests and no skips.
  All 95 method identities matched the earlier selection.
- The instrumented 3.14.5 process covered 3,134 lines and 2,045
  branch outcomes across 26 files. It retained every hit from the
  [previous run](#2026-12-30--final-tooling-order-and-coverage)
  and added 15 lines and eight outcomes in the two runners.
  Repeating the original comparison retained all 883 lines and
  618 outcomes in eight unchanged files and all 949 mapped lines
  in nine changed files. See the [replacement checks](#2026-12-30--transported-test-counts)
  for the 61 unmatched lines. Child interpreters are excluded.

Evidence under `.rust_test_logs/test-audit-20261226/` includes
`tools-pool-proof.log`, `tooling-pool.json`, `pytest-tools-pool.xml`,
`paths-tooling-pool-*.log`, `tooling-reverse-pool.log`, `surface-pool.log`,
`bridge-311-tooling-pool.log`, `scheduler-pool-*.log`, `selectors-pool/`,
`linux-314-*-pool.log`, `wrapper-ci-pool.xml`, `selected-pool.log`,
`coverage-tooling-pool/` and `tool-lines-pool.log`.

### 2026-12-30 — Repeated bodies and parameter values

**Keep the two resident restart methods.** Compared bodies after
removing test names and source locations. Julia's parser returned
139 distinct item bodies. Rust's `syn` returned 112 distinct blocks.
Python's syntax tree gave 406 distinct bodies for 407 definitions,
excluding method docstrings and decorators. The one match was
`test_real_resident_rejection_restart_stopping` and
`test_native_rejection_retry_restart_and_stopping`. The
[shared assertion helper](../../python-native/tests/_resident.py#L24)
serves different equations and bindings.

| Setup | Native entry | Forward steps accepted | Restart steps accepted |
|---|---|---:|---:|
| Real cubic field, 16 time samples and nine bins | `solve_real` | 7 | 7 |
| Complex envelope, eight samples and eight bins | `solve_envelope` | 12 | 9 |

On the installed CPU wheel both orders in both families rejected one
forward step, saved 19 positions and restarted over the last ten.
The maximum relative field difference was 6.579e-16 against 1e-6.
I changed the reported rejection count from one to zero in memory for
one binding at a time. Exactly its two order variants failed at the
count comparison. The other two passed. All four passed before and
after with matching counts. The first diagnostic expected pytest to
print an exception class in short output. Repeated the control with
the actual assertion type, location and compared values.

**Keep the parameter variants.** Recollected the two Python suites
and matched their registered identities and recorded order. Compared
parameter values within each method, including types, signed zeros,
array shape and bytes, dictionary order, callable code and captured
values. Added explicit mock sentinel support after the first wrapper
probe stopped at `sentinel.gas`. All 44 variants across 13 wrapper
methods and all 887 across 117 standalone methods were distinct
within their methods. The remaining 122 Python cases in those suites
were unparameterized. No two of the 715 unittest displays within
the same method repeated. These comparisons detect literal repeats.
The [case reviews](#review-register) address overlap in behavior.

Evidence under `.rust_test_logs/test-audit-20261226/` includes
`compare-bodies.{py,jl,rs}`, `compared-{python,julia,rust}.log`,
`params-2-{standalone,wrapper}.log`, `param-list.py`,
`resident-control.py`, `resident-injection-2.log` and
`resident-injection-2/results.json`.

### 2026-12-30 — Repeating numerical comparisons with fixed threads

**Keep the individual numerical limits.** Rechecked the 86 native
Julia items on Julia 1.12.6 with TestItemRunner 1.1.5 in an isolated
checkout. Ran `LUNA_TEST_GROUP=rust julia --startup-file=no --project -L "$o/serial-native-hook.jl" test/runtests.jl`
with four Julia threads and BLAS and OpenMP set to four, then twice
with all three set to one. The hook records settings and loaded files.
The package reported FFTW estimate mode with 16 and one FFTW threads
respectively. All 398 input hashes matched before and after each run.
The project, release library, compiled image checksums, package search
path and private first depot were unchanged.

- Each run passed 5,607 assertions and skipped 43 device checks.
  Each had one optional device probe, 42 stepper requests correctly
  refused by the CPU build and one intentional scan dimension error.
  The [device gate](#2026-12-30--required-device-and-fallback-verification)
  covered the skipped checks. Each native group recorded 312 labelled
  numerical observations containing 495 values.
- The two isolated single-thread runs reproduced all 495 printed
  values in order. The isolated four-thread run agreed with the
  [parallel CPU gate](#2026-12-30--final-cpu-gate-and-individual-skip-checks)
  on all observations including multiplicities and pairs. The log
  order between workers is immaterial.
- The isolated four- and one-thread runs used the same label order.
  Comparing by position, 354 of 495 values matched exactly. Among
  the 82 accepted and requested field pairs the maximum absolute
  difference was below 1.803e-13. For 98 step errors it was below
  5.80e-18. Dispersion, higher-mode and profile diagnostics agreed.
- The [full serial suite](#2026-12-30--independent-serial-run-on-the-reviewed-inputs)
  also ran with one thread. Against the isolated native group it
  matched 293 values exactly by metric. A one-to-one match of the
  field pairs gave a bound below 1.233e-13. Sorted step errors
  differed by less than 3.224e-18. Group selection and prior process
  state can differ here. The observations alone cannot isolate a
  cause or assign changes to a particular case.

See `.rust_test_logs/test-audit-20261226/` under `thread-comparison/`,
`thread-repeat/`, `serial-native.sh`, `serial-repeat.sh`,
`thread-comparison-final.log`, `thread-repeat-final.log` and
`repeat-ordered.log`.

### 2026-12-30 — Final local workflow run on Julia 1.12.6

**Accept the isolated repeat.** Used TestItemRunner 1.1.5 and
`python3 test/parallel_group_tests.py --group GROUP --max-workers N --ci`
with two workers per group and one for examples. Ran all eight groups
on Linux with an independent checkout and first writable Julia depot.
No item report was requested. All 15 workers exited zero, with
**15,682 passes and 45 skips**. All 139 assignments and the counts
per worker matched the [1.13.6 run with item reports](#2026-12-30--final-local-workflow-run-on-julia-1136).
Under the workflow settings the queue subprocess selection becomes
one skip. Its four child sets contributed 30 passes in the
[local CPU gate](#2026-12-30--final-cpu-gate-and-individual-skip-checks).

- Both physics workers passed again, with 1,884 and 1,651 checks.
  The preceding [isolated run](#2026-12-30--isolated-physics-worker-and-empty-mode)
  agreed. Retain the [interrupted run](#2026-12-30--physics-worker-signal-during-local-verification)
  as failed. Its 14 other worker summaries matched this repeat, but
  none of the seven interrupted items count toward a passing run.
  The cause of the signal remains unresolved.
- Verified the 398 input hashes ten times. The Julia package files
  kept their size, inode and digest throughout. Only the `.ji`
  modification time changed. Compared the copies to the working
  tree again after [two Python scheduler tests changed](#2026-12-30--scheduler-failures-and-worker-budgets).
  The only difference on 1.12.6 was that test module. The 1.13.6
  copy additionally has its own manifest. The Julia sources, worker
  commands, scheduler and release library matched.
- The ten Julia warnings on each version covered five compatibility
  calls including the [mirror delegation](#2026-12-30--mirror-and-spectral-phase-warnings),
  two forced overwrites, two injected queue failures and one
  optional GPU probe. Verified the 42 device requests and matching
  CPU refusals, invalid scan shape and legacy field comparison.
  Neither version logged a method redefinition.
- The mixture error was zero with a relative Kerr effect of
  1.377188. Scalar ADK changed the spectrum by 0.259338. The maximum
  scalar and vector discrepancy was below 1.51e-12. In the two
  versions' native groups, 363 of 495 labelled values agreed exactly
  by metric. A one-to-one match of all 82 accepted and requested
  field pairs gave differences below 2.942e-13 absolute. The largest
  difference in sorted step errors was below 3.399e-18. See the
  [limits on this comparison](#2026-12-30--repeating-numerical-comparisons-with-fixed-threads).

**Coverage.** Both LCOV readers found 6,440 implementation lines on
1.12.6. The 32 implementation files and CPU library agreed with the
comparison inputs. Retained 6,384 of 6,388 former hits and reached 56
new lines. Of the 91 group and line pairs that lost a hit, 87 ran
in another group. The other four were the [QDHT method headers](#2026-12-30--qdht-function-declarations-in-coverage).
Confirmed 374 calls per real method and nine per complex method.
The two dispatch controls each passed 72 assertions. No previously
exercised operation was left unexplained.

LCOV alone would miss 55 test files on both versions. Their 59
items account for 3,451 passes and 39 skips in the item reports.
Restricting the search to the assigned worker increases the gap to
57 files and 63 items, accounting for 3,576 passes and 42 skips.
Matched the worker assignments and totals to those items and to
the [register](#review-register). The only two items entirely skipped
under the workflow settings ran separately with CUDA (116 passes)
and four Julia threads (23 passes). The [scan ownership control](#2026-12-30--scan-argument-ownership-without-a-file-hit)
demonstrates that a failing assertion can also lack a file hit.

Evidence in `.rust_test_logs/test-audit-20261226/` includes `private/`,
`private-physics/`, `all-verified.log`, `private-verified.log`,
`private-results.log`, `interrupted-final.log`, `signal-final.log`,
`jl-private-full.log`, `transfers-private.tsv`, `qdht-private-final.log`,
`item-evidence-private.tsv`, `case-final.log`, `warnings-final.tsv`,
`native-diagnostics-final.tsv`, `cross-complete.log` and `runtime-complete.log`.

### 2026-12-30 — Final test audit reconciliation

**Complete locally.** Every case in the [review register](#review-register)
has a decision and verification. No review is blocked. Of the original
1,382 identities, 1,279 survive unchanged in name. The
[transition table](test-audit/transitions.tsv) accounts for the other
103 and one split. The suite gained 180 identities, including renamed
and parameterized cases, bringing the total to **1,459**. Of these,
66 cover additions with no predecessor. The register links to 96
review entries through 2,177 references.

**What changed.** Strengthened independent numerical comparisons,
backend selection checks, failure controls and fixture cleanup.
Removed redundant assertions where stronger checks retained the
inputs. For example, the [dispersion tests](#2026-12-27--six-julia-kernel-cases)
still compare all 2,912 frequency bins across 11 configurations.
Verified that an unmatched item, an empty group, a failed sibling,
malformed reports and duplicated result names cannot silently give
a passing gate. The [workflow](../../.github/workflows/run_tests.yml)
now selects every Python tooling module. Matched all 139 positive
scheduling estimates across the eight manifests against actual
assignments, including 31 file and item name pairs. These local
estimates include concurrent load.

| Final local selection | Outcome |
|---|---|
| [Julia CPU](#2026-12-30--final-cpu-gate-and-individual-skip-checks) and [serial](#2026-12-30--independent-serial-run-on-the-reviewed-inputs) | 139 items each. Both passed 15,712 assertions with 44 skips. |
| [Required CUDA](#2026-12-30--required-device-and-fallback-verification) and [threaded callback](#2026-12-30--combined-wrapper-selection-and-threaded-callbacks) | 8,771 and 23 passes. Zero skips. Exercised all 44 CPU skips. |
| [Missing library](#2026-12-30--final-mixture-and-discovery-checks-on-five-julia-versions) | 10,623 passes and 88 skips. Every skip has a recorded alternate run. |
| Local workflow on [Julia 1.12.6](#2026-12-30--final-local-workflow-run-on-julia-1126) and [1.13.6](#2026-12-30--final-local-workflow-run-on-julia-1136) | 15,682 passes and 45 skips each. The CPU gate covers the additional queue selection. |
| [Rust](#2026-12-30--rust-coverage-after-consolidation) | 111 direct cases and one queue child on each build. Eight required HDF5 repeats. |
| [Python with Julia](#2026-12-30--comparing-the-python-wrapper-before-and-after-review) and [tooling](#2026-12-30--tooling-verification-with-sibling-workers) | 53 wrapper cases with integration required. 155 tooling methods with 715 subtests. |
| [Standalone wheels](#2026-12-30--standalone-wheels-on-four-python-versions) | On CPython 3.11–3.14, 1,000 cases per source rebuild, 39 per direct build and 17 offline examples per installation. [Both wheel origins](#2026-12-30--full-installed-suites) also passed all 1,000 on 3.14.6. |
| [Julia examples](#2026-12-30--full-example-inventory) and [manual](#2026-12-30--colormap-signature-and-manual) | All 53 full scripts completed with rendering. Six doctest blocks, 27 pages and 1,825 local links and assets checked. |

**Coverage after consolidation.** Verified the [shared assertions](#2026-12-30--assertions-in-shared-helpers)
and [matching bodies](#2026-12-30--repeated-bodies-and-parameter-values).
The Rust CPU comparison retained 5,312 implementation lines and
gained 627. Both Python libraries retained all previously observed
lines and conditional edges. The [standalone comparison](#2026-12-30--standalone-coverage-after-consolidation)
added 20 lines and 44 edges, the wrapper eight lines and 22 edges.
The Julia comparison accounted for all 6,388 original line hits,
including four [declarations](#2026-12-30--qdht-function-declarations-in-coverage)
whose bodies remained active. These are observed paths. Independent
references and negative controls remain essential.

**Remaining issues and limits.** The [backlog](BACKLOG.md#findings-from-the-test-audit)
tracks 22 findings separately. The [benchmark correctness gate](#2026-12-30--numerical-admission-by-workload-and-size)
returned failure. It admitted 109 comparisons, excluded 32 on
numerical limits and lacked a valid independent reference for six.
Kept all exclusions and the frozen data. The
[VUV run](#2026-12-30--repeating-the-vuv-demonstration-and-focused-checks)
and [physics worker](#2026-12-30--physics-worker-signal-during-local-verification)
each encountered a Julia unwinder signal. I shared the physics
worker's writable depot with a diagnostic that replaced the compiled
package. The isolated reruns passed. The timing does not establish
the cause. Excluded interrupted and invalid setup attempts. Validation
was local on Linux x86_64. No hosted CI, macOS, Windows, ARM,
publication or deployment was performed for this audit.

**Handoff.** Preserved the initial uncommitted work on `4cb62814`.
See [source scope](#2026-12-30--scope-and-local-source-identity) and
the [work log](native-port/PORT_LOG.md#2026-12-30--test-audit-completion--codex).
No commit or push. Local evidence under `.rust_test_logs/test-audit-20261226/`
includes `case-final.log`, `definitions-final.log`, `timing-final.log`,
`reconcile-final.log`, `tables-verified.log`, `assertions-final.log`,
`shared-final.log`, `compare-local-final.log`, `source-check/verify-final.log`
and `final-local.sha256`.

### 2027-01-02 — Regression checks for the audit findings

**Improve** the affected cases as part of the follow-up work. The
[December register](#review-register) describes the audited revision.
Keep its membership, dispositions, failures and exclusions frozen.
This entry covers later changes. Existing assertions remain in their
original owners unless identified below. No cases were retired.

| Coverage | Decision and independent control |
|---|---|
| `native_comparison.jl`, `native_spatial.jl`, `native_modal.jl` | Check both dense orders at interior and endpoint-adjacent positions in nonmonotone order. Show that a stale operator is distinguishable, verify the direct operator and take another step. Keep accepted and saved states separate. |
| `dispersion_comparison.jl`, `test_dispersion_rust.jl`, `native_gradient.jl`, `test_native_zdep_linop.jl` | Check signed reduced loss against the scalar mode and the propagated attenuation against the constant operator. Use a 1024-bit scalar derivative to check both implementations of the graded frame. |
| `test_linops.jl` | Preserve exact equality in the delegated frame. Check the wrapper again after accounting for its analytic group delay. Direct equality between different frames caused ten failures. |
| `test_native_modal.jl`, `native_modal.jl`, `cuda_modal.jl`, Rust diffraction tests | Include higher radial orders and projections beyond the original first two roots. Keep absolute errors near Bessel zeros, trajectory checks and nonlinear controls. |
| `native_raman.jl`, `native_portable_tests.rs`, CUDA native tests, `test_real_pulses.py` | Preserve even Nyquist and the last positive odd bin, including repeated calls. Compare a single envelope vibration with independent sampled convolution and a response-off control at two resolutions. Keep carrier and rotational comparisons separate. |
| `test_maths.jl` | Check DC and integer frequency offsets for both parities. Test the Wigner time and frequency axes, peak and intensity marginal. |
| `test_stats.jl` | Track a known branch across a miss, delayed acquisition and a changing validity interval. Exercise bounded helium and constant-fill controls. A domain error in a sign probe may be recoverable. An unrelated error must propagate. |
| `test_utils.jl`, `test_output.jl` | Compare file bytes on refusal. Cover aliases, nested groups, metadata, siblings, shape changes and a failed forced conversion. Reopen after the failure to check the old value and absence of temporary data. Keep solution resume independent. |
| `amalthea/tests/test_scans_io.jl`, `test_queueexec_concurrency.jl` | Distinguish invalid indices, missing files and lost active claims from completed queues and normal retirement. Keep actual process participation. |
| `amalthea/src/ionization.rs`, `cuda_native.rs` | Check nonfinite PPT rates against the clamped endpoint, with strict rejection before the scan and a valid retry on the same handle. |
| `load_package.jl`, `test_stepper_rust.jl` | Remove the temporary environment override. Check availability of both runtime pointers, restore state after the missing-pointer test and verify a real cold and warm legacy solve. |
| `test_interface.jl`, `test_fields.jl`, `test_modes.jl` | Check propagated splitting for Gaussian, sech, custom and data pulses. Compare whole real-FFT spectra with independently shifted pulses and the signed phase at the carrier. Preserve linear input, mixed field and mode types, explicit gas reconstruction, count-first table mirrors and signed dispersion. |
| `test_dynamic_materials.jl`, `test_ionisation.jl` | Read a real TOML file and compare the gas and glass parameters and named-tuple registration. Keep omitted, integer, float, missing and nonzero direct PPT corrections, vector and accelerated calls and the material defaults. |
| `test_native_points.py` | The previous unweighted overflow reproducer must now reject nonfinite projection output. Exercise scalar and vector batches, repeated rows and recovery. Retain weighted reduction and the independent consumer check. |
| `backend_controls.jl`, `native_mixture.jl` | Return the checked eligibility exception for inspection. Use an actual plasma response with scratch storage and require a bounded explanation with geometry, species and fallback advice in all four geometries. |
| `test_stats.jl`, `check_plotting.jl` | Keep density arithmetic and labels in the ordinary suite. Add separate real PyPlot processes for both BLAS load orders. Compare the actual data for mode and species rows at different positions, 5, 6 and 18 modes, single selections, subsets and sums. Draw the figures and check legend bounds. |
| `test_interface.jl` defaults | Require a meaningful rejection for Boolean, PPT and ADK envelope plasma. Leave the six low-level unsupported comparisons visible. A rejected request supplies no numerical reference. |

See the [follow-up queue](BACKLOG.md#findings-from-the-test-audit)
and [dated evidence](native-port/PORT_LOG.md#2027-01-02--numerical-corrections-after-the-audit--codex).
The optional plotting check requires the plotting environment and
two fresh Julia processes. It is separate from ordinary package discovery.

### 2027-01-02 — CPU workload admission — Codex

**Admit** the 32 comparisons previously excluded on numerical grounds.
**Keep** the other 109 admissions and all six unsupported references.
The [new per-size table](test-audit/fixtures-2027-01-02.tsv) includes
the original decision in `previous`. The [December register](test-audit/fixtures.tsv)
continues to describe the audited revision. See the [reconciliation and command](native-port/PORT_LOG.md#2027-01-02--cpu-workload-admission--codex).
These are local numerical comparisons, with no change to performance
baselines or the separately recorded upstream exclusions.

### 2027-01-02 — Independent dispersion and hardware controls

**Improve** `test/test_stats.jl`. The adaptive derivative and a check
using that same derivative could agree at a false zero. Retain the
multi-root synthetic case and add selected VUV positions with independent
256-bit three-point differences of the full propagation constant. Check
which branch is followed, verify the signs close enough to separate
adjacent crossings and include a true absence and a return to the inlet.
Check both capillary models with and without loss at 800 nm.

**Improve** `test/cuda_raman.jl`. The first hardware run exposed the
difference between a sampled impulse and a recurrence. Keep the direct
device versus CPU stage and trajectory bounds and the 2e-5 feature
floor. Add an independent Julia stage check and tighten the envelope
vibration trajectory bound to 1e-12. Reuse the three temporal grids
in `test/native_gnlse.jl` for CUDA and CPU from the existing sampled
SDO item in `test/test_native_raman_sio2.jl`. Require actual dispatch
and the same feature controls on each backend. A CPU-only build reports
one additional device skip. See [the numerical checks](native-port/PORT_LOG.md#2027-01-02--cuda-sampled-envelope-vibration--codex).

**Add** a Rust test of sampled Raman installation in `cuda_native.rs`.
Inject an upload failure before any response is active, compare the
unchanged Kerr stage, allow a retry and reject a second install.
The existing silica test covers replacement of an active response,
which has different semantics. Preserve both tests.

### 2027-01-02 — Checking fallback coverage after the fixes

**Keep** both discovery roots and all 139 Julia test items. The
[post-fix checks](native-port/PORT_LOG.md#2027-01-02--fallback-coverage-and-worker-partitions--codex)
reconciled the detailed Julia-only run by path and occurrence.
The 13 added sets cover mixed field types, envelope diagnostics,
polarisation, frequency and Wigner axes, HDF5 duplicates, lost queue
claims, mixture statistics and dispersion tracking. The December
register remains the record of the original review. Alternate
execution of conditional checks requires matching the skipped path
to an actual run, including any nested device checks.

### 2027-01-02 — Cladding slopes and graded profile comparisons

**Keep and separate** the standalone Python tests for public mode
dispersion, propagation frame and linear operator assembly. The public
derivative is still useful even when the solver uses a different,
more accurate expression. Inject the actual frame at each sample
position together with the index. Check the selected callback and
density. Retain all 18 failing profiles from the first installed
wheel run and the original 1e-13 limit. The mixture layout stays
independent.

**Add** a cross-check in `python-native/tests/test_profiles.py`
against the derivative of the complete propagation constant at 1024
bits. Use all gases, ultraviolet HE, TE and TM modes, both models,
both loss settings, vacuum and extrapolation. In `test/test_maths.jl`
retain the ordinary spline accuracy tests and add a real and complex
difference within one Float64 rounding interval, comparing with
Dierckx. This distinguishes the precision of the evaluator from
the precision of a spline fit. Suppressing the silica slope would
fail 25 configurations. See the [first wheel results and derivative controls](native-port/PORT_LOG.md#2027-01-02--independent-python-frames-and-the-silica-slope--codex).

### 2027-01-02 — Missing wavelengths and the next material lookup

**Extend** the existing real helium gradient check in
`test/test_stats.jl`. Two full adaptive trajectories ended at
different in-guide positions. At the first, the fourth mode has
no crossing. At the second, neither higher mode crosses. Check
the absent indices, independent signs for each remaining mode,
negative curvature controls for missing modes and recovery of
all four. Keep the scalar checks and compare with the collection
tracker. This replaces a single final-position check, preserving
its fourth-mode samples.

**Extend** the spline query history in `test/test_maths.jl` with
nonfinite first and repeated queries and a point just below a knot
that rounds to it. Check each index against binary search. Probe
the actual silica cladding after a NaN and compare with a fresh
fit. The original VUV failure could change an operator entry as
well as a reported wavelength. See the [cache design and reproducer](native-port/PLANS.md#preserve-the-spline-interval-after-missing-dispersion).

### 2027-01-02 — Envelope transforms and point responses

**Add** `portable_envelope_points_match_isotropic_kerr` in
`amalthea/src/native_portable_tests.rs`. Synthesize a signed Fourier
series directly, including the negative Nyquist bin. Use the isotropic
Kerr identity to check both cross terms independently of the expanded
kernel. Compare the direct DFT after a nonuniform window and complex
frequency factors. Exercise one and two components at 8 and 12 time
samples with 8 spectral bins. Require a measurable response and exact
zero between identical nonzero points so stale samples are observable.

**Add** `odd_envelope_retains_the_two_outer_halves` to check the
project's existing odd-grid convention in both directions. Poison
the output first. A blanket equal-length shortcut would retain an
extra bin. **Extend** the existing portable DFT and input-preservation
test in `amalthea/src/transforms.rs` to 256, the size of both timed
cases. Keep worker scratch, oversampling, Raman and adaptive retry
tests. They check state, eligibility and evaluation budgets outside
the direct-transform oracle. No cases retired.
See the [implementation and paired checks](native-port/PORT_LOG.md#2027-01-02--envelope-transforms-and-modal-timings--codex).

### 2027-01-02 — Which tests detect stale modal samples

**Keep** both the direct DFT in `amalthea/src/native_portable_tests.rs`
and the single-polarisation envelope comparisons in
`test/test_native_modal_env.jl`. The portable point test detects
conjugation, time window, scaling and stale scalar and vector samples
on the paths used by the wheel. Its scalar path uses the mode average.
It still passes with stale samples in the one-component
`modal_temporal` loop. Julia exercises that loop for both values of
`full`. Its existing `check_step!` rejects that change even before
checking a complete trajectory. The odd-grid case detects a dropped
restriction in either transform direction. See the [deliberate faults and controls](native-port/PORT_LOG.md#2027-01-02--sensitivity-of-the-modal-checks--codex).

### 2027-01-02 — Continuous-wave fluctuation check

**Keep all six assertions** in `CW fields` in `test/test_fields.jl`.
Reused the windowed power matrix for the average and the fluctuation
check. Each row contains one time sample from five seeded signals.
Compute their sample standard deviation and average over time.
The original dimensional reduction raises a `MethodError` on the
combination of Statistics 1.11.1 and Julia 1.14.0-rc2. A two-row
matrix reproduced the exception outside Amalthea. Keep the
[original acceptance criteria](native-port/PLANS.md#continuous-wave-power-fluctuations)
and verify that identical columns fail the diversity check.
The compatibility probes belong in the validation record. The
package tests do not assert that a particular version of Statistics
must fail.

### 2027-01-02 — Julia coverage after the follow-up changes

**Retain all 139 items.** The [CPU run](native-port/PORT_LOG.md#2027-01-02--eight-cpu-groups-after-the-modal-changes--codex)
and [Julia-only run](native-port/PORT_LOG.md#2027-01-02--fallback-and-continuous-wave-compatibility--codex)
both matched serial discovery in 120 files. All active sets reported
zero broken assertions. The [hardware check](native-port/PORT_LOG.md#2027-01-02--final-cuda-validation--codex)
and the four-thread Julia run account for all 47 CPU skips. The
Julia-only run's 88 skips each have a passing counterpart.

**Move** the three oscillator grid sets in
`test/test_native_raman_sio2.jl` below `CPU` and exercise the same
resolutions below `CUDA`. Relative to December, each old 35-check
grid now has 38 CPU checks. The increasing-size assertion moved
to the parent of the CPU grids. Those 115 checks run again with
device dispatch required. Every other earlier set path in the
CPU and device comparisons remains present. The two new
higher-order device controls and the additional oscillator
comparison account for the change from 44 to 47 CPU skips.

**Keep** the six continuous-wave checks on all supported Julia
versions. Repeated the updated fields group from a new build and
again in a copy without the native library. The 129 set paths and
646 passes matched the full runs exactly. On Julia 1.10.14, 1.11.9,
1.12.6, 1.13.6 and 1.14.0-rc2 the row-wise computation exceeded 17 W
on the seeded ensemble. Repeated copies of one signal gave less than
3.15e-16 W. The prior computation matched each of the 55,027 row
deviations wherever it ran. The failure with Statistics 1.11.1 on
the release candidate, its dependency control and the successful
reruns are [recorded together](native-port/PORT_LOG.md#2027-01-02--fallback-and-continuous-wave-compatibility--codex).

### 2027-01-02 — Follow-up case register

**Keep all 1,459 identities from the [December review](#review-register).**
Add the nine cases below. No identity was retired or replaced during
this follow-up. There are now **1,468 recorded identities**, of which
1,467 run directly and one is a helper. The December tables and
their review links remain unchanged.

| Suite | December | Current | Verification |
|---|---:|---:|---|
| Julia | 139 | 139 | [All eight groups and alternate runs](#2027-01-02--julia-coverage-after-the-follow-up-changes) |
| Rust | 112 | 118 | [117 tests and a child process](native-port/PORT_LOG.md#2027-01-02--rust-checks-with-explicit-numerical-libraries--codex), including [device execution](native-port/PORT_LOG.md#2027-01-02--final-cuda-validation--codex) |
| Julia-backed Python | 53 | 53 | [Wrapper assertions](native-port/PORT_LOG.md#2027-01-02--python-wrapper-test-tooling-and-manual--codex) |
| Standalone Python | 1,000 | 1,003 | [Installed wheels and regenerated Julia data](native-port/PORT_LOG.md#2027-01-02--fresh-julia-references-and-the-installed-python-wheel--codex) |
| Test and release tooling | 155 | 155 | [Tooling methods and 715 subtests](native-port/PORT_LOG.md#2027-01-02--python-wrapper-test-tooling-and-manual--codex) |

The Rust parent starts `queue_worker` explicitly. The 39 checkout
smoke tests occur in the full wheel suite. The wrapper command
discovers 42 methods also in the tooling run. Count each case once,
regardless of the number of builds, platforms, workers or assertions.

| New identity | What the test must detect |
|---|---|
| `cuda_native::tests::hilbert_mask_preserves_even_and_odd_edges_in_each_column` | A wrong weight for DC, the even Nyquist bin or the highest positive odd bin in any [device column](../../amalthea/src/cuda_native.rs#L6642). |
| `cuda_native::tests::resident_ppt_checks_strict_errors_before_scan_and_recovers` | A strict [device rate error](../../amalthea/src/cuda_native.rs#L6685) ignored before integration, or a stale flag on a valid retry. |
| `cuda_native::tests::sampled_raman_setup_checks_inputs_and_recovers_after_upload_failure` | [Invalid samples or a failed upload](../../amalthea/src/cuda_native.rs#L7019) corrupting an existing configuration. |
| `native::portable_tests::odd_envelope_retains_the_two_outer_halves` | A shortcut retaining an extra bin on an [odd grid](../../amalthea/src/native_portable_tests.rs#L139) in either direction. |
| `native::portable_tests::portable_envelope_points_match_isotropic_kerr` | [Scalar or vector response errors](../../amalthea/src/native_portable_tests.rs#L62) in the window, scale, conjugation or reused scratch. Compare with a direct DFT and an independent Kerr identity. |
| `native::portable_tests::portable_hilbert_retains_nyquist_and_highest_odd_frequency` | Loss of a real-signal edge or contamination by an earlier [portable transform](../../amalthea/src/native_portable_tests.rs#L160). |
| `test_pressure_frames_against_full_beta_derivative` | A missing wall derivative or a frame error at vacuum or beyond the guide. The [Python calculation](../../python-native/tests/test_profiles.py#L85) uses an independent 1024-bit Julia reference. |
| `test_analytic_signal_dc_nyquist_and_ownership[8]` | A doubled or deleted [even Nyquist component](../../python-native/tests/test_real_pulses.py#L47). Require unchanged input and owned output. |
| `test_analytic_signal_dc_nyquist_and_ownership[9]` | A real-only or deleted [last positive odd component](../../python-native/tests/test_real_pulses.py#L47). Check the complex exponential, input and ownership. |

The [changes within existing tests](#2027-01-02--regression-checks-for-the-audit-findings)
include the [continuous-wave calculation](#2027-01-02--continuous-wave-fluctuation-check)
and [modal sensitivity controls](#2027-01-02--which-tests-detect-stale-modal-samples).
The identity comparison used `python3 "$o/caseproof.py"` with
`o=.rust_test_logs/priority-20270102` in the repository root.
See `caseproof.log` and `new-cases.json`.

### 2027-01-02 — Final workload comparisons

**Keep all 141 admissions and six unsupported comparisons.**
The [January table](test-audit/fixtures-2027-01-02.tsv) now records
the final implementation after the cladding, cache and modal work.
The `previous` column still refers to the [December audit](test-audit/fixtures.tsv).
All 109 earlier passes and the 32 recovered cases met their original
criteria. Each size retains both envelope-plasma failures. No cases
or controls were removed.

| Size | Already passed in December | Recovered | Unsupported |
|---|---:|---:|---:|
| Small | 43 | 4 | 2 |
| Medium | 33 | 14 | 2 |
| Large | 33 | 14 | 2 |

Compared with the [first January check](#2027-01-02--cpu-workload-admission--codex),
39 rows changed numerically and none changed decision. The largest
solve error among recovered cases fell from 4.300e-8 to 1.708e-10.
Retain both sets of results. The [verification record](native-port/PORT_LOG.md#2027-01-02--final-workload-comparisons--codex)
gives the archived paths, error margins and the reason each strict
command still returns 1. A public rejection does not supply a
physical reference for [complex-envelope ionisation](native-port/PLANS.md#complex-envelope-fields).
