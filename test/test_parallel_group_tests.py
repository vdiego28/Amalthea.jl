"""Unit coverage for the local/GitHub LPT test scheduler."""

import contextlib
import importlib.util
import io
from pathlib import Path
import tempfile
from threading import Event
import sys
import unittest
from unittest import mock


SCHEDULER_PATH = Path(__file__).with_name("parallel_group_tests.py")
SPEC = importlib.util.spec_from_file_location("parallel_group_tests", SCHEDULER_PATH)
SCHEDULER = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SCHEDULER)

FULL_GATE_PATH = Path(__file__).with_name("run_full_gate.py")
FULL_GATE_SPEC = importlib.util.spec_from_file_location("run_full_gate", FULL_GATE_PATH)
FULL_GATE = importlib.util.module_from_spec(FULL_GATE_SPEC)
with mock.patch.object(sys, "path", sys.path.copy()):
    FULL_GATE_SPEC.loader.exec_module(FULL_GATE)


class SchedulerTests(unittest.TestCase):
    def test_parallel_run_precompiles_worker_environment_before_fanout(self):
        with tempfile.TemporaryDirectory() as tmp:
            log_dir = Path(tmp)
            events = []
            files = ("a.jl", "b.jl")

            def fake_precompile(path, ci=False):
                self.assertEqual(path, log_dir)
                self.assertTrue(ci)
                events.append("preflight")

            def fake_run_bucket(
                group, bucket_id, items, log_path, n_workers=1, ci=False
            ):
                self.assertEqual(events, ["preflight"])
                self.assertEqual(group, "fields")
                self.assertEqual(items, [files[bucket_id]])
                self.assertEqual(n_workers, 2)
                self.assertTrue(ci)
                log_path.write_text(
                    "Test Summary: | Pass Total\n"
                    "Package       | 1    1\n",
                    encoding="utf-8",
                )
                return bucket_id, 0

            with (
                mock.patch.object(SCHEDULER, "precompile_worker_environment", fake_precompile),
                mock.patch.object(SCHEDULER, "run_bucket", fake_run_bucket),
                contextlib.redirect_stdout(io.StringIO()),
            ):
                results, _ = SCHEDULER.run_groups(
                    {"fields": [[name] for name in files]}, log_dir, ci=True
                )

            self.assertEqual(events, ["preflight"])
            self.assertEqual(results["fields"], (0, 2, 2))

    def test_serial_preflight_uses_worker_options_and_reports_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            log_dir = Path(tmp)
            failed = mock.Mock(returncode=1)
            output = io.StringIO()

            def fake_run(command, **kwargs):
                self.assertIn("--check-bounds=yes", command)
                self.assertIn("--compiled-modules=yes", command)
                self.assertIn('using TestItemRunner; include("test/load_package.jl")', command)
                self.assertEqual(kwargs["cwd"], SCHEDULER.REPO_ROOT)
                kwargs["stdout"].write("extension precompile failed\n")
                return failed

            with mock.patch.object(
                SCHEDULER.subprocess, "run", side_effect=fake_run
            ), contextlib.redirect_stdout(output):
                with self.assertRaisesRegex(
                    RuntimeError, "parallel workers were not launched"
                ):
                    SCHEDULER.precompile_worker_environment(log_dir, ci=True)

            emitted = output.getvalue()
            self.assertIn("BEGIN FAILED WORKER LOG", emitted)
            self.assertIn("extension precompile failed", emitted)

    def test_ci_run_prints_assignments_heartbeats_and_completion(self):
        with tempfile.TemporaryDirectory() as tmp:
            log_dir = Path(tmp)
            heartbeat = Event()
            read_activity = SCHEDULER.worker_activity

            def observe(path):
                result = read_activity(path)
                if result[1].startswith("Package"):
                    heartbeat.set()
                return result

            def fake_run_bucket(
                group, bucket_id, items, log_path, n_workers=1, ci=False
            ):
                log_path.write_text(
                    "working on test_visible.jl\n"
                    "Test Summary: | Pass Total\n"
                    "Package       | 1    1\n",
                    encoding="utf-8",
                )
                self.assertTrue(heartbeat.wait(timeout=5), "worker progress was never sampled")
                return bucket_id, 0

            output = io.StringIO()
            with mock.patch.object(SCHEDULER, "run_bucket", fake_run_bucket), \
                    mock.patch.object(SCHEDULER, "worker_activity", observe):
                with mock.patch.object(
                    SCHEDULER, "CI_HEARTBEAT_SECONDS", 0.01
                ):
                    with contextlib.redirect_stdout(output):
                        results, _ = SCHEDULER.run_groups(
                            {"rust": [["test_visible.jl"]]}, log_dir, ci=True
                        )

            emitted = output.getvalue()
            self.assertEqual(results["rust"], (0, 1, 1))
            self.assertIn("worker 0 assigned 1 items", emitted)
            self.assertIn("still running after", emitted)
            self.assertIn("latest: Package       | 1    1", emitted)
            self.assertIn("worker 0: process completed rc=0", emitted)

    def test_live_worker_activity_reports_latest_bounded_line(self):
        with tempfile.TemporaryDirectory() as tmp:
            log_path = Path(tmp) / "worker.log"
            log_path.write_text(
                "completed setup\n\ncurrently testing " + "x" * 300 + "\n",
                encoding="utf-8",
            )

            byte_count, latest = SCHEDULER.worker_activity(log_path, max_chars=80)

            self.assertEqual(byte_count, log_path.stat().st_size)
            self.assertEqual(len(latest), 80)
            self.assertTrue(latest.startswith("…"))
            self.assertTrue(latest.endswith("x" * 79))

    def test_failed_worker_log_is_emitted_in_full_as_utf8(self):
        # The first worker can fail after a passing summary, report a failed
        # assertion despite exit zero, or die before producing any counts.
        # A successful sibling must not clear the failure or hide its log.
        bins = {"physics": [["failed.jl"], ["sibling.jl"]], "rust": [["other.jl"]]}
        for rc, summary, expected in (
            (1, "Test Summary: | Pass Total\nPackage | 1 1\n", (1, 4, 4)),
            (0, "Test Summary: | Pass Fail Total\nPackage | 1 1 2\n", (1, 4, 5)),
            (-11, "", (1, 3, 3)),
        ):
            with self.subTest(rc=rc), tempfile.TemporaryDirectory() as tmp:
                log_dir = Path(tmp)
                failed_log = log_dir / "physics_worker0.log"
                content = summary + "first failure: λ ≠ β\nstack trace\n"

                def run_bucket(group, bucket_id, items, log_path, n_workers, ci):
                    if group == "physics" and bucket_id == 0:
                        log_path.write_text(content, encoding="utf-8")
                        return bucket_id, rc
                    count = 3 if group == "physics" else 5
                    log_path.write_text(
                        f"Test Summary: | Pass Total\nPackage | {count} {count}\n",
                        encoding="utf-8",
                    )
                    return bucket_id, 0

                output = io.StringIO()
                with (
                    mock.patch.object(SCHEDULER, "precompile_worker_environment"),
                    mock.patch.object(SCHEDULER, "run_bucket", run_bucket),
                    contextlib.redirect_stdout(output),
                ):
                    results, _ = SCHEDULER.run_groups(bins, log_dir)

                self.assertEqual(results, {"physics": expected, "rust": (0, 5, 5)})
                emitted = output.getvalue()
                start = f"BEGIN FAILED WORKER LOG: {failed_log}"
                end = f"END FAILED WORKER LOG: {failed_log}"
                self.assertEqual(emitted.count("BEGIN FAILED WORKER LOG:"), 1)
                self.assertIn(start, emitted)
                self.assertIn(end, emitted)
                self.assertIn(content, emitted[emitted.index(start):emitted.index(end)])

    def test_failed_worker_log_is_safe_for_cp1252_stdout(self):
        with tempfile.TemporaryDirectory() as tmp:
            log_path = Path(tmp) / "worker.log"
            log_path.write_text("passed ✓; failed λ\n", encoding="utf-8")
            raw_output = io.BytesIO()
            cp1252_output = io.TextIOWrapper(raw_output, encoding="cp1252")

            with contextlib.redirect_stdout(cp1252_output):
                SCHEDULER.emit_failure_log(log_path)
            cp1252_output.flush()
            emitted = raw_output.getvalue().decode("cp1252")

            self.assertIn(r"passed \u2713; failed \u03bb", emitted)

    def test_declaration_discovery_reads_utf8_explicitly(self):
        source = '@testitem "Unicode ω" tags=[:physics] begin\nend\n'
        path = Path("unicode_test.jl")

        with mock.patch.object(Path, "read_text", return_value=source) as read_text:
            self.assertEqual(
                SCHEDULER._testitems_in(path),
                [("Unicode ω", {"physics"})],
            )

        read_text.assert_called_once_with(encoding="utf-8")

    def test_multi_item_files_are_independently_schedulable(self):
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp).resolve()
            primary, other = repo / "test", repo / "secondary"
            primary.mkdir()
            other.mkdir()
            roots = repo / "roots.txt"
            roots.write_text("# roots\ntest\n\nsecondary\n", encoding="utf-8")
            first = '@testitem "first ω" tags=[:sim_interface] begin\nend\n'
            (primary / "a.jl").write_text(
                first + '@testitem "second" tags=[:sim_interface] begin\nend\n'
                '@testitem "other" tags=[:io] begin\nend\n', encoding="utf-8",
            )
            (other / "a.jl").write_text(first, encoding="utf-8")
            with mock.patch.multiple(SCHEDULER, REPO_ROOT=repo, TEST_DIR=primary,
                                     TEST_ROOTS_FILE=roots):
                self.assertEqual(SCHEDULER.discover_group_items("sim-interface"),
                                 ["a.jl::first ω", "a.jl::second", "secondary/a.jl"])
                self.assertEqual(SCHEDULER.discover_group_items("io"), ["a.jl"])
                self.assertEqual(SCHEDULER.discover_group_files("sim_interface"),
                                 ["a.jl", "secondary/a.jl"])

    def test_legacy_file_timing_is_divided_between_items(self):
        items = ["test_many.jl::first", "test_many.jl::second", "test_one.jl"]
        resolved = SCHEDULER.resolved_item_timings(
            items, {"test_many.jl": 20.0, "test_one.jl": 3.0}
        )

        self.assertEqual(
            resolved,
            {
                "test_many.jl::first": 10.0,
                "test_many.jl::second": 10.0,
                "test_one.jl": 3.0,
            },
        )

    def test_safe_log_stems_cannot_escape_or_alias(self):
        identities = [
            "amalthea/tests/test_gpu_cuda.jl",
            "test_interface.jl::Interface LunaPulse",
            "test_interface.jl::Interface/LunaPulse",
        ]
        stems = [SCHEDULER.safe_log_stem(identity) for identity in identities]

        self.assertEqual(len(stems), len(set(stems)))
        self.assertTrue(all("/" not in stem and "\\" not in stem for stem in stems))

    def test_ci_command_preserves_julia_runtest_safety_and_coverage_flags(self):
        log_path = Path("physics_worker0.log").resolve()
        command = SCHEDULER.julia_bucket_command(log_path, ci=True)

        self.assertIn("--check-bounds=yes", command)
        self.assertIn("--depwarn=yes", command)
        self.assertIn("--compiled-modules=yes", command)
        self.assertIn("--inline=yes", command)
        self.assertIn("--code-coverage=user", command)
        self.assertIn(
            f"--code-coverage={log_path.with_suffix('.coverage.info')}", command
        )
        self.assertEqual(command[-1], str(SCHEDULER.BUCKET_RUNNER))
        self.assertNotIn("--check-bounds=yes",
                         SCHEDULER.julia_bucket_command(log_path))

    def test_lpt_places_heaviest_items_on_different_workers(self):
        items = ["heavy-a", "heavy-b", "small-a", "small-b"]
        timings = {
            "heavy-a": 10.0,
            "heavy-b": 9.0,
            "small-a": 2.0,
            "small-b": 1.0,
        }

        bins, loads = SCHEDULER.lpt_bins(items, timings, 2)

        self.assertCountEqual([item for bucket in bins for item in bucket], items)
        self.assertEqual(loads, [11.0, 11.0])
        self.assertTrue(
            all(len(set(bucket) & {"heavy-a", "heavy-b"}) == 1 for bucket in bins)
        )

    def test_summary_uses_package_row_and_counts_explicit_skips(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "worker.log"
            for content, expected in [
                ("Test Summary: | Pass Total\ninner | 7 7\n"
                 "\033[32mTest Summary:\033[0m | Pass Broken Total Time\n"
                 "Package | 2 1 3 1.2s\n", (2, 3, True)),
                ("Test Summary: | Broken Total\nPackage | 1 1\n", (0, 1, True)),
                ("Test Summary: | Pass Fail Error Total\nPackage | 2 1 3 6\n", (2, 6, False)),
            ]:
                with self.subTest(content=content):
                    path.write_text(content, encoding="utf-8")
                    self.assertEqual(SCHEDULER.parse_summary(path), expected)

    def test_incomplete_or_empty_package_results_fail_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "worker.log"
            for row in ("inner | 1 1", "Package | 0 0", "Package | 1",
                        "Package | 2 3", "Package | 1 ?", "Package | -1 -1", ""):
                with self.subTest(row=row):
                    path.write_text("Test Summary: | Pass Total\n" + row, encoding="utf-8")
                    self.assertFalse(SCHEDULER.parse_summary(path)[2])

    def test_missing_group_fails_even_if_another_group_passes(self):
        with tempfile.TemporaryDirectory() as tmp:
            for groups in (["missing"], ["io", "missing"]):
                with self.subTest(groups=groups), mock.patch.object(
                    FULL_GATE, "prepare_group_bins",
                    side_effect=lambda group, *_: None if group == "missing" else [["io.jl"]],
                ), mock.patch.object(
                    FULL_GATE, "run_groups", return_value=({"io": (0, 1, 1)}, 0.1),
                ), mock.patch("sys.argv", ["gate", "--log-dir", tmp, "--groups", *groups]), \
                        contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(FULL_GATE.main(), 1)

    def test_timing_refresh_round_trips_exact_item_keys(self):
        with tempfile.TemporaryDirectory() as tmp:
            log_dir = Path(tmp)
            manifest = log_dir / "timings.txt"
            manifest.write_text("# Δt in seconds\nobsolete.jl 9.0\n", encoding="utf-8")
            durations = {"modes.jl::second mode": 2.875, "modes.jl::first mode": 1.125}
            now = 0.0

            def probe(command, *, stdout, env, **kwargs):
                nonlocal now
                now += durations[env["LUNA_BUCKET_ITEMS"]]
                stdout.write("Test Summary: | Pass Total\nPackage | 1 1\n")
                return mock.Mock(returncode=0)

            # One worker advances the private clock once for each measured item.
            with (
                mock.patch.object(SCHEDULER, "time", time=lambda: now),
                mock.patch.object(SCHEDULER.subprocess, "run", side_effect=probe),
                contextlib.redirect_stdout(io.StringIO()),
            ):
                measured = SCHEDULER.update_timings(
                    "physics", list(durations), 1, log_dir, manifest
                )

            self.assertEqual(measured, durations)
            self.assertEqual(
                manifest.read_text(encoding="utf-8").splitlines(),
                ["# Δt in seconds", "modes.jl::first mode 1.1", "modes.jl::second mode 2.9"],
            )
            self.assertEqual(
                SCHEDULER.load_timings(manifest),
                {"modes.jl::first mode": 1.1, "modes.jl::second mode": 2.9},
            )

    def test_failed_timing_probe_does_not_overwrite_manifest(self):
        for rc in (1, 0):
            with self.subTest(rc=rc), tempfile.TemporaryDirectory() as tmp:
                tmp_path = Path(tmp)
                timings_path = tmp_path / "timings.txt"
                timings_path.write_text("existing.jl 12.0\n", encoding="utf-8")

                def probe(command, *, stdout, rc=rc, **kwargs):
                    if rc:
                        stdout.write("Test Summary: | Pass Total\nPackage | 1 1\n")
                    return mock.Mock(returncode=rc)

                with mock.patch.object(
                    SCHEDULER.subprocess, "run", side_effect=probe
                ), contextlib.redirect_stdout(io.StringIO()):
                    with self.assertRaisesRegex(RuntimeError, r"broken\.jl") as raised:
                        SCHEDULER.update_timings(
                            "rust", ["broken.jl"], 1, tmp_path, timings_path
                        )
                self.assertIn(f"rc={rc}", str(raised.exception))
                self.assertEqual(timings_path.read_text(encoding="utf-8"), "existing.jl 12.0\n")

    def test_default_local_batches_do_not_oversubscribe_reference_budget(self):
        # Exercise the CLI, discovery and bin packing. Intercept only the
        # launch so a limit that never reaches the scheduler cannot pass.
        batches = []

        def record_batch(group_bins, log_dir):
            batches.append(group_bins)
            return {group: (0, 1, 1) for group in group_bins}, 0.0

        with (
            tempfile.TemporaryDirectory() as tmp,
            mock.patch("sys.argv", ["gate", "--log-dir", tmp]),
            mock.patch.object(FULL_GATE, "run_groups", record_batch),
            contextlib.redirect_stdout(io.StringIO()),
        ):
            self.assertEqual(FULL_GATE.main(), 0)

        self.assertCountEqual(
            [group for batch in batches for group in batch], FULL_GATE.GROUPS
        )
        self.assertTrue(any(len(batch) > 1 for batch in batches))
        for batch in batches:
            workers = sum(len(bins) for bins in batch.values())
            self.assertLessEqual(workers, FULL_GATE.DEFAULT_MAX_WORKERS, list(batch))
            for group, bins in batch.items():
                self.assertTrue(bins and all(bins), group)
                if len(batch) > 1:
                    self.assertLessEqual(len(bins), FULL_GATE.DEFAULT_BATCH_WORKERS[group], group)
                self.assertCountEqual(
                    [item for bucket in bins for item in bucket],
                    SCHEDULER.discover_group_items(group),
                    group,
                )


if __name__ == "__main__":
    unittest.main()
