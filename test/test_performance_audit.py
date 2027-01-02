"""Regression tests for the CPU fixture checks, independent of benchmark speed."""
import contextlib
import io
import json
import math
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import tomllib
import unittest
from unittest.mock import patch

HERE = Path(__file__).resolve().parent / "performance_audit"
with patch.object(sys, "path", [str(HERE), *sys.path]):
    import run_correctness as checks
    import audit_checks
    import diagnose_modal_cubature as modal
    import validate_inventory
    import analyze_matrices
    import capture_baseline
    import probe_upstream
    import run_apple_quick_test


def report(**changes):
    values = dict(fixture="modeavg_real_ppt", size="small", field_length=513,
                  single_step_relative_error=1e-15, single_step_tolerance=1e-12,
                  accepted_relative_error=1e-10, requested_relative_error=1e-11,
                  fixed_solve_relative_error=1e-10, fixed_solve_tolerance=1e-6,
                  feature_effect_relative=.01, feature_effect_tolerance=1e-6,
                  native_separation=.01, backend="cpu")
    return "".join(f"{k}={v}\n" for k, v in (values | changes).items())


class FixtureChecks(unittest.TestCase):
    def run_report(self, output):
        proc = subprocess.CompletedProcess([], 0, output, "")
        with patch.object(checks.subprocess, "run", return_value=proc):
            return checks.run_one("modeavg_real_ppt", "small", 3)

    def test_success_requires_complete_numerical_evidence(self):
        record = self.run_report(report())
        self.assertIs(record["passed"], True)
        self.assertEqual(record["field_length"], 513)
        self.assertEqual(record["native_separation"], .01)
        outputs = ["", report() + "backend=cpu\n", report().replace("native_separation=0.01\n", "")]
        for change in (
            dict(fixture="other"), dict(size="large"), dict(backend="cuda"),
            dict(field_length=0), dict(field_length=2.5), dict(field_length=257),
            dict(single_step_relative_error=""),
            dict(single_step_relative_error=-1), dict(single_step_relative_error=1e-12),
            dict(fixed_solve_relative_error=math.nan), dict(fixed_solve_relative_error=1e-6),
            dict(requested_relative_error=1e-4), dict(accepted_relative_error=1e-5),
            dict(fixed_solve_tolerance=1e-3), dict(feature_effect_relative=math.inf),
            dict(feature_effect_relative=1e-6), dict(native_separation=0),
            dict(feature_effect_tolerance=1e-9), dict(feature_effect_relative=3e-6),
            dict(single_step_tolerance=1e-3),
        ):
            outputs.append(report(**change))
        for output in outputs:
            with self.subTest(output=output):
                failure = self.run_report(output)
                self.assertIs(failure["passed"], False)
                self.assertTrue(failure["stderr"])
                self.assertEqual(failure["stdout"], output)

    def test_current_acceptance_requires_trajectory_and_feature_evidence(self):
        passing = self.run_report(report())
        frozen = {k: v for k, v in passing.items()
                  if k not in ("requested_relative_error", "accepted_relative_error", "native_separation")}
        legacy = {"schema_version": 1, "size": "small", "results": [frozen]}
        with self.assertRaises(ValueError):
            audit_checks.gate_records(legacy, "small")
        self.assertEqual(audit_checks.gate_records(legacy, "small", historical=True),
                         {frozen["fixture"]: frozen})
        # Tiny noise effects tighten the field limit instead of disappearing.
        close = report(fixed_solve_tolerance=5e-10, feature_effect_relative=2e-9,
                       feature_effect_tolerance=5e-10)
        row = self.run_report(close)
        self.assertFalse(row["passed"])  # PPT must also clear the 1e-8 floor
        noise = "modeavg_real_shotnoise"
        proc = subprocess.CompletedProcess([], 0, close.replace("modeavg_real_ppt", noise), "")
        with patch.object(checks.subprocess, "run", return_value=proc):
            self.assertTrue(checks.run_one(noise, "small", 3)["passed"])

    def test_timeout_can_be_written_to_checkpoint(self):
        timeout = subprocess.TimeoutExpired(["julia"], 2, output=b"part\xffial", stderr=b"error")
        with patch.object(checks.subprocess, "run", side_effect=timeout):
            row = checks.run_one("modeavg_real_kerr", "small", 2)
        stored = json.loads(json.dumps(row))
        self.assertIs(stored["passed"], False)
        self.assertIn("part", stored["stdout"])
        self.assertIn("timed out", stored["stderr"])

    def test_resume_rejects_duplicate_and_invalid_successes(self):
        passing = self.run_report(report())
        for rows in ([passing, passing], [passing | {"backend": "cuda"}],
                     [passing | {"passed": "false"}], [passing | {"size": "large"}],
                     [passing | {"native_separation": 0}], [passing | {"field_length": 1}]):
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                checks.gate_records({"schema_version": 2, "size": "small", "results": rows}, "small")


class FieldChecks(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.path = Path(work.name) / "sample.json.field.bin"

    def test_public_results_reject_fallback_and_stale_dispatch(self):
        destination = Path("public.json")
        for backend, expected, other in (("julia", "PreconStepper", "RustNativeStepper"),
                                         ("rust", "RustNativeStepper", "PreconStepper")):
            identity = dict(backend=backend, config="phase_c_reconstruction", julia_threads=1)
            row = dict(**identity, field_path="public.json.field.bin", elapsed_seconds=.1,
                       field_length=1, field_norm=1.)
            def record(name):
                return row | {"stepper_type": f"Amalthea.RK45.{name}{{Vector{{ComplexF64}}}}"}
            audit_checks.check_sample(record(expected), destination, **identity)
            for invalid in (row, record(other), record("Wrong" + expected)):
                with self.subTest(backend=backend, row=invalid), self.assertRaises(ValueError):
                    audit_checks.check_sample(invalid, destination, **identity)

    def test_raw_complex_pairs_and_truncation(self):
        self.path.write_bytes(struct.pack("=4d", 1., 2., .5, -3.))
        self.assertEqual(audit_checks.read_complex_field(self.path), [1+2j, .5-3j])
        for bad in (b"", b"x", bytes(8), bytes(24), struct.pack("=dd", 0., math.inf)):
            self.path.write_bytes(bad)
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                audit_checks.read_complex_field(self.path)

    def test_relative_error_has_a_nonzero_reference_at_all_scales(self):
        for scale in (1., 1e-250, 1e230):
            expected = [3*scale, 4j*scale]
            with self.subTest(scale=scale):
                self.assertAlmostEqual(audit_checks.relative_error([4*scale, 4j*scale], expected), .2)
                self.assertEqual(audit_checks.relative_error([0., 0.], expected), 1.)
        for actual, reference in (([], []), ([1], [1, 1]), ([0], [0]),
                                  ([math.nan], [1]), ([1], [math.inf])):
            with self.subTest(actual=actual, reference=reference), self.assertRaises(ValueError):
                audit_checks.relative_error(actual, reference)

    def test_modal_projection_separates_gain_and_shared_spatial_error(self):
        first = [1 + 2j, -3j, 0j]
        for fixture, second, third in (
            ("modal_real_scalar", 0.478542289418902, 0.0221346035564553),
            ("modal_real_general_modes", 0.160744119589553, -0.301169876537968),
        ):
            with self.subTest(fixture=fixture):
                # Two mode columns in Julia memory order. Doubling the entire
                # field changes its amplitude but preserves the spatial ratio.
                field = first + [second * z for z in first]
                gain = modal.compare_rhs(fixture, [3, 2], field, [2 * z for z in field])
                self.assertAlmostEqual(gain["first_mode_relative_error"], 1)
                self.assertAlmostEqual(gain["rhs_relative_error"], 1)
                for backend in ("julia", "rust"):
                    self.assertLess(gain[f"{backend}_projection_relative_error"], 1e-14)

                # A missing second mode in both outputs defeats pairwise checks.
                lost = first + [0j] * 3
                shared = modal.compare_rhs(fixture, [3, 2], lost, lost)
                self.assertEqual(shared["rhs_relative_error"], 0)
                for backend in ("julia", "rust"):
                    self.assertAlmostEqual(shared[f"{backend}_projection_relative_error"],
                                           second / math.hypot(1, second))
                shifted = modal.compare_rhs(fixture, [3, 2], field, lost)
                self.assertEqual(shifted["first_mode_relative_error"], 0)
                self.assertLess(shifted["julia_projection_relative_error"], 1e-14)
                self.assertGreater(shifted["rust_projection_relative_error"], 0.15)
                # The first two Bessel roots stay below 8. The third crosses
                # the approximation boundary and has opposite signs here.
                for modes in (4, 8):
                    with self.subTest(modes=modes):
                        truncated = field + [0j] * (3 * (modes - 2))
                        restored = truncated.copy()
                        restored[6:9] = [third * z for z in first]
                        higher = modal.compare_rhs(fixture, [3, modes], restored, truncated)
                        missing = higher["rust_projection_relative_error"]
                        self.assertGreater(missing, 0.01)
                        self.assertLess(higher["julia_projection_relative_error"], 0.15 * missing)

                with self.assertRaisesRegex(ValueError, "nonzero reference"):
                    modal.compare_rhs(fixture, [3, 2], field, [0j] * 3 + first)
                with self.assertRaisesRegex(ValueError, "shape"):
                    modal.compare_rhs(fixture, [2, 3], field, field)

    def test_timed_sample_identity_and_retained_field(self):
        destination = self.path.with_suffix("").with_suffix("")
        # The small real radial fixture has 257 spectral bins and eight radii.
        length = 257 * 8
        self.path.write_bytes(struct.pack("=dd", 1., 0.) + bytes(16 * (length - 1)))
        sample = dict(fixture="radial_real_kerr", size="small", backend="rust",
                      measurement="fixed_step", elapsed_seconds=.125, field_length=length,
                      field_shape=[257, 8], input_field_shape=[257, 8],
                      n_time=512, n_time_oversampled=1024, n_spectral=257,
                      field_path=str(self.path), accepted_steps=1,
                      rejected_steps=0, measurement_repetitions=1, julia_threads=1,
                      native_threads=1, final_t=0., final_tn=1e-4, field_norm=1.)
        identity = {key: sample[key] for key in ("fixture", "size", "backend", "measurement", "julia_threads")}
        audit_checks.check_sample(sample, destination, **identity)
        self.assertEqual(audit_checks.sample_field(sample), [1+0j] + [0j] * (length - 1))
        for change in (dict(fixture="wrong"), dict(backend="julia"), dict(size="medium"),
                       dict(measurement="fixed_rhs"), dict(julia_threads=2),
                       dict(julia_threads=True), dict(native_threads=True),
                       dict(elapsed_seconds=0), dict(elapsed_seconds=math.nan),
                       dict(accepted_steps=0), dict(rejected_steps=1), dict(field_shape=[2]),
                       dict(field_shape=[8, 257]), dict(input_field_shape=[8, 257]),
                       dict(input_field_shape=[257., 8]), dict(n_spectral=256),
                       dict(n_time=256), dict(n_time_oversampled=2048),
                       dict(n_time_oversampled=1024.), dict(field_shape=[1], field_length=1),
                       dict(final_tn=0), dict(final_t=math.nan), dict(native_threads=0),
                       dict(field_norm=math.inf), dict(accepted_steps=True),
                       dict(field_path=str(destination))):
            with self.subTest(change=change), self.assertRaises(ValueError):
                audit_checks.check_sample(sample | change, destination, **identity)
        self.path.write_bytes(bytes(32))
        with self.assertRaises(ValueError):
            audit_checks.sample_field(sample)


class Checkpoints(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.directory = Path(tmp.name)

    def test_baseline_and_apple_diagnostics_preserve_frozen_outputs(self):
        frozen = self.directory / "results"
        frozen.mkdir()
        work = self.directory / "local"
        for module, filename, flags, status in (
                (capture_baseline, "baseline.json", [], 1),
                (run_apple_quick_test, "apple-quick.json", ["--allow-non-apple", "--dry-run"], 0)):
            path = frozen / filename
            path.write_bytes(b"previous report")
            with (self.subTest(report=filename),
                  patch.object(module, "HERE", self.directory),
                  patch.object(module, "WORK", work),
                  patch.object(sys, "argv", ["diagnostic", *flags]),
                  patch.object(module, "run", return_value={}),
                  patch.object(module, "text", return_value="", create=True),
                  contextlib.redirect_stdout(io.StringIO())):
                self.assertEqual(module.main(), status)
                self.assertEqual(path.read_bytes(), b"previous report")
                report = json.loads((work / filename).read_text())
                if module is capture_baseline:
                    self.assertIs(report["validation"]["passed"], False)
                    self.assertTrue(any("status" in s for s in report["validation"]["problems"]))
                else:
                    self.assertIs(report["dry_run"], True)
                    self.assertEqual(report["levers"], {})

    def test_baseline_distinguishes_runtime_and_test_edits(self):
        for path in ("src/Maths.jl", "amalthea/src/lib.rs", "amalthea/build.rs",
                     "amalthea/Cargo.lock", "amalthea/Cargo.toml", "amalthea/.cargo/config.toml",
                     "Project.toml", "Manifest.toml", "test/performance_audit/upstream/Manifest.toml"):
            with self.subTest(path=path):
                self.assertTrue(capture_baseline.runtime_input(path))
        for path in ("docs/dev/BACKLOG.md", "test/test_validate.py", "amalthea/benches/stepper_bench.rs",
                     "Project.toml.notes"):
            with self.subTest(path=path):
                self.assertFalse(capture_baseline.runtime_input(path))

    def test_upstream_exit_and_restart_require_measured_equivalence(self):
        output = self.directory / "probe.json"
        name = "modeavg_real_kerr"
        base = dict(fixture=name, declared="required")
        equivalent = base | {"status": "equivalent", "relative_error": 0.}
        def invoke(record, *flags):
            argv = ["probe", "--output", str(output), "--fixture", name, *flags]
            with (patch.object(sys, "argv", argv), contextlib.redirect_stdout(io.StringIO()),
                  patch.object(probe_upstream, "probe_one", return_value=record) as launch):
                status = probe_upstream.main()
                self.assertEqual(json.loads(output.read_text())["fixtures"], [record])
                return status, launch.call_count
        self.assertEqual(invoke(equivalent), (0, 1))
        for status in ("fork_timeout", "fork_fixture_failed", "unavailable",
                       "upstream_timeout", "numerically_different"):
            bad = base | {"status": status}
            if status == "numerically_different":
                bad["relative_error"] = 1e-6
            with self.subTest(status=status):
                self.assertEqual(invoke(bad), (1, 1))
                self.assertEqual(invoke(equivalent, "--resume"), (0, 1))

        # A positive label alone cannot replace the compared fields.
        self.assertEqual(invoke(equivalent, "--resume"), (0, 1))
        for suffix, backend in (("fork", "julia"), ("upstream", "upstream")):
            path = output.with_suffix("") / f"{name}-{suffix}.json"
            field = Path(str(path) + ".field.bin")
            field.write_bytes(struct.pack("=dd", 1., 0.) + bytes(16 * 256))
            record = dict(fixture=name, size="small", backend=backend,
                          measurement="fixed_solve_raw", julia_threads=1,
                          elapsed_seconds=.01, field_length=257, field_shape=[257],
                          input_field_shape=[257], n_spectral=257, n_time=512, n_time_oversampled=1024,
                          field_path=str(field), field_norm=1., measurement_repetitions=1,
                          accepted_steps=3, rejected_steps=0, final_t=.2, final_tn=.3)
            path.write_text(json.dumps(record))
        self.assertEqual(invoke(equivalent, "--resume"), (0, 0))
        field.write_bytes(struct.pack("=dd", 0., 1.) + bytes(16 * 256))
        self.assertEqual(invoke(equivalent, "--resume"), (0, 1))
        previous = json.loads(output.read_text())
        for change in (dict(fixtures=[equivalent, equivalent]), dict(upstream_project="elsewhere"),
                       dict(size="large"), dict(schema_version=True)):
            output.write_text(json.dumps(previous | change))
            with (self.subTest(change=change), contextlib.redirect_stderr(io.StringIO()),
                  self.assertRaises(SystemExit) as stopped):
                invoke(equivalent, "--resume")
            self.assertEqual(stopped.exception.code, 2)


class RecordedEvidence(unittest.TestCase):
    def test_shape_reproduction_compares_all_cells_by_identity(self):
        frozen = HERE / "results/fixture-shapes.jsonl"
        rows = [json.loads(line) for line in frozen.read_text().splitlines()]

        def verify(path):
            with (patch.object(sys, "argv", ["check", "--observed", str(path)]),
                  contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO())):
                return validate_inventory.main()

        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "shapes.jsonl"
            alias = Path(tmp) / "same.jsonl"
            self.assertEqual(verify(frozen), 1)
            if sys.platform != "win32":
                alias.symlink_to(frozen)
                self.assertEqual(verify(alias), 1)

            def write():
                output.write_text("".join(json.dumps(r) + "\n" for r in reversed(rows)))

            write()
            self.assertEqual(verify(output), 0)
            # This is a valid rFFT layout, but it belongs to a larger grid.
            row = next(r for r in rows if r["fixture"] == "modeavg_real_kerr" and r["size"] == "small")
            row.update(n_time=1024, n_time_oversampled=2048, n_spectral=513,
                       field_shape=[513], field_length=513)
            write()
            self.assertEqual(verify(output), 1)

    def test_fixture_shape_inventory(self):
        path = HERE / "results/fixture-shapes.jsonl"
        rows = [json.loads(line) for line in path.read_text().splitlines()]
        inventory = tomllib.loads((HERE / "workloads.toml").read_text())
        fixtures = {f["id"]: f for f in inventory["fixture"]}
        self.assertCountEqual(fixtures, checks.FIXTURES)
        self.assertEqual(len(rows), 147)
        self.assertEqual(validate_inventory.shape_errors(rows, fixtures), [])
        for bad in (rows[1:], rows + rows[:1]):
            with self.subTest(count=len(bad)):
                self.assertTrue(validate_inventory.shape_errors(bad, fixtures))
        positions = {(r["fixture"], r["size"]): i for i, r in enumerate(rows)}
        changes = {
            "modeavg_real_kerr": [dict(field_length=1), dict(n_time_oversampled=1),
                                  dict(n_spectral=1), dict(n_time=True), dict(n_time=256),
                                  dict(n_time_oversampled=1024.5), dict(field_length=257.)],
            "modeavg_env_kerr": [dict(n_time=256), dict(n_time_oversampled=513)],
            "modal_real_general_modes": [dict(field_shape=[257, 3], field_length=771)],
            "free_real_kerr": [dict(field_shape=[257, 8, 6])],
        }
        for name, mutations in changes.items():
            pos = positions[name, "small"]
            for change in mutations:
                bad = rows.copy()
                bad[pos] = rows[pos] | change
                with self.subTest(fixture=name, change=change):
                    self.assertTrue(validate_inventory.shape_errors(bad, fixtures))

    @staticmethod
    def matrix(case="modeavg_real_ppt", **changes):
        reference = dict(fixture=case, backend="julia", median_seconds=.1, samples=10,
                         relative_mad=.03, bootstrap_ci_half_width_relative=.05,
                         allocated_bytes_median=480, peak_rss_bytes_median=None,
                         accepted_steps=5, rejected_steps=0)
        if changes.get("measurement") == "fixed_rhs":
            reference["accepted_steps"] = 0
        target = reference | {"backend": "rust", "median_seconds": .05}
        success = dict(fixture=case, backend="rust", relative_error=1e-12,
                       source="final-timed-sample-field", timed_batch_final_field_relative_error=1e-12,
                       tolerance=1e-6, passed=True)
        return dict(schema_version=2, cells=[reference, target], correctness=[success],
                    measurement="adaptive_solve", size="medium", threads=1) | changes

    def test_report_requires_complete_stable_pairs(self):
        data = self.matrix()
        reference, target = data["cells"]
        success, = data["correctness"]
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "result.json"
            path.write_text(json.dumps(data))
            self.assertEqual(analyze_matrices.load_matrix(path), data)
            corrupt = [dict(schema_version=True), dict(schema_version=2.0),
                       dict(include_upstream=0), dict(threads=True), dict(threads=0),
                       dict(size="unknown"), dict(measurement="invalid"),
                       dict(correctness=[success | {"source": "other"}]),
                       dict(correctness=[success | {"timed_batch_final_field_relative_error": 1e-5}]),
                       dict(cells=[]), dict(cells=[reference]), dict(correctness=[]),
                       dict(cells=[reference, target, target]), dict(correctness=[success, success]),
                       dict(correctness=[success | {"relative_error": 1e-5}]),
                       dict(correctness=[success | {"passed": False}])]
            for patch in (dict(median_seconds=0), dict(median_seconds=math.inf), dict(samples=9),
                          dict(relative_mad=math.nan), dict(relative_mad=.031),
                          dict(bootstrap_ci_half_width_relative=.051)):
                corrupt.append(dict(cells=[reference, target | patch]))
            for change in corrupt:
                path.write_text(json.dumps(data | change))
                with self.subTest(change=change), self.assertRaises(ValueError):
                    analyze_matrices.load_matrix(path)

    def test_repeated_rhs_uses_the_separate_step_check(self):
        data = self.matrix(measurement="fixed_rhs")
        check, = data["correctness"]
        check.update(source="current-strict-single-step-gate",
                     timed_batch_final_field_relative_error=.01, relative_error=1e-14, tolerance=1e-12)
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "matrix.json"
            path.write_text(json.dumps(data))
            self.assertEqual(analyze_matrices.load_matrix(path), data)
            invalid = self.matrix(measurement="fixed_step")
            invalid["correctness"] = [check]
            path.write_text(json.dumps(invalid))
            with self.assertRaisesRegex(ValueError, "unexpected numerical reference"):
                analyze_matrices.load_matrix(path)
            check["timed_batch_final_field_relative_error"] = math.nan
            path.write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError, "invalid batch field error"):
                analyze_matrices.load_matrix(path)

    def test_cross_file_overlap_cannot_weight_a_workload_twice(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            output = root / "report.json"
            sources = []
            for index, changes in enumerate(({}, {"size": "small"}, {"measurement": "fixed_solve"},
                                          {"threads": 2}, {"case": "modeavg_real_kerr"})):
                source = root / f"{index}.json"
                source.write_text(json.dumps(self.matrix(**changes)))
                sources.append(str(source))

            def analyze(*paths):
                args = ["analyze_matrices.py", *paths, "--output", str(output)]
                with patch.object(sys, "argv", args), contextlib.redirect_stdout(io.StringIO()):
                    analyze_matrices.main()

            analyze(*sources)
            prior = output.read_bytes()
            result = json.loads(prior)
            self.assertEqual(len(result["rows"]), 5)
            self.assertEqual(result["adaptive_summary"]["medium_large_cells"], 3)
            self.assertTrue(all(row["rust_speedup_over_julia"] == 2. for row in result["rows"]))

            overlap = self.matrix()
            distinct = self.matrix(case="modeavg_real_kerr")
            for key in ("cells", "correctness"):
                overlap[key].extend(distinct[key])
            other = root / "different-name.json"
            other.write_text(json.dumps(overlap))
            for duplicate in (sources[0], str(other)):
                with self.subTest(duplicate=Path(duplicate).name):
                    with self.assertRaisesRegex(ValueError, "duplicate.*modeavg_real_ppt"):
                        analyze(sources[0], duplicate)
                    self.assertEqual(output.read_bytes(), prior)


if __name__ == "__main__":
    unittest.main()
