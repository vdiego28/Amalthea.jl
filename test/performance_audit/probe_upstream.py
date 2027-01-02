#!/usr/bin/env python3
"""Probe pinned upstream API availability and numerical equivalence."""

from __future__ import annotations

import argparse
import concurrent.futures
import datetime as dt
import json
import os
import pathlib
import subprocess
import tomllib

from audit_checks import WORK, check_sample, gate_records, relative_error, sample_field


HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def run(
    command: list[str], env: dict[str, str], timeout: int
) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        command, cwd=ROOT, env=env, text=True, capture_output=True,
        timeout=timeout,
    )


def probe_one(
    fixture: dict, upstream_project: pathlib.Path, output_root: pathlib.Path,
    timeout: int, size: str,
) -> dict:
    fixture_id = fixture["id"]
    env = os.environ.copy()
    env.update(
        {
            "JULIA_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "MPLCONFIGDIR": "/tmp/matplotlib-audit",
            "AMALTHEA_NATIVE_GPU": "off",
            "AMALTHEA_USE_RUST_CUDA_NATIVE": "0",
            "AMALTHEA_AUDIT_FFTW_MODE": "estimate",
            "AMALTHEA_AUDIT_WARMUPS": "0",
        }
    )
    fork_output = output_root / f"{fixture_id}-fork.json"
    upstream_output = output_root / f"{fixture_id}-upstream.json"
    fork_env = env
    upstream_env = env.copy()
    if "AMALTHEA_UPSTREAM_DEPOT" in env:
        upstream_env["JULIA_DEPOT_PATH"] = env["AMALTHEA_UPSTREAM_DEPOT"]
    try:
        fork = run(
            [
                "julia", "--startup-file=no", "--project",
                str(HERE / "run_sample.jl"), fixture_id, size, "julia",
                "fixed_solve_raw", str(fork_output),
            ],
            fork_env, timeout,
        )
    except subprocess.TimeoutExpired:
        return {"fixture": fixture_id, "declared": fixture["upstream"],
                "status": "fork_timeout"}
    if fork.returncode:
        return {
            "fixture": fixture_id,
            "declared": fixture["upstream"],
            "status": "fork_fixture_failed",
            "stderr": fork.stderr,
        }
    try:
        upstream = run(
            [
                "julia", "--startup-file=no", f"--project={upstream_project}",
                str(HERE / "run_upstream_sample.jl"), fixture_id, size,
                # Raw state avoids upstream's known dense-output FSAL defect.
                "fixed_solve_raw", str(upstream_output),
            ],
            upstream_env, timeout,
        )
    except subprocess.TimeoutExpired:
        return {"fixture": fixture_id, "declared": fixture["upstream"],
                "status": "upstream_timeout"}
    if upstream.returncode:
        return {
            "fixture": fixture_id,
            "declared": fixture["upstream"],
            "status": "unavailable",
            "stderr": upstream.stderr,
        }
    return compare_fields(fixture, output_root, size)


def compare_fields(fixture: dict, output_root: pathlib.Path, size: str) -> dict:
    fixture_id = fixture["id"]
    fork_output = output_root / f"{fixture_id}-fork.json"
    upstream_output = output_root / f"{fixture_id}-upstream.json"
    fork_sample = json.loads(fork_output.read_text())
    upstream_sample = json.loads(upstream_output.read_text())
    for sample, output, backend in ((fork_sample, fork_output, "julia"),
                                    (upstream_sample, upstream_output, "upstream")):
        check_sample(sample, output, fixture=fixture_id, backend=backend, size=size,
                     measurement="fixed_solve_raw", julia_threads=1)
    if fork_sample["field_shape"] != upstream_sample["field_shape"]:
        raise ValueError(f"field shape mismatch: {fixture_id}")
    error = relative_error(sample_field(upstream_sample), sample_field(fork_sample))
    return {
        "fixture": fixture_id,
        "declared": fixture["upstream"],
        "status": "equivalent" if error < 1e-6 else "numerically_different",
        "relative_error": error,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--upstream-project", type=pathlib.Path,
        default=pathlib.Path("/tmp/amalthea-upstream-0a52ffb"),
    )
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--size", choices=("small", "medium", "large"), default="small")
    parser.add_argument("--timeout", type=int, default=600)
    parser.add_argument("--fixture", action="append")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument(
        "--correctness-gate", type=pathlib.Path,
        help="only probe fixtures that passed this size-matched gate JSON",
    )
    parser.add_argument(
        "--output", type=pathlib.Path,
        default=WORK / "upstream-probe.json",
    )
    args = parser.parse_args()
    with (HERE / "workloads.toml").open("rb") as inventory_file:
        fixtures = [
            item for item in tomllib.load(inventory_file)["fixture"]
            if item["upstream"] != "unavailable"
        ]
    if min(args.workers, args.timeout) <= 0:
        parser.error("workers and timeout must be positive")
    if args.fixture:
        requested = set(args.fixture)
        if len(requested) != len(args.fixture):
            parser.error("duplicate fixture selection")
        fixtures = [item for item in fixtures if item["id"] in requested]
        missing = requested - {item["id"] for item in fixtures}
        if missing:
            raise SystemExit(f"unknown or unavailable fixtures: {sorted(missing)}")
    if args.correctness_gate:
        gate = json.loads(args.correctness_gate.read_text(encoding="utf-8"))
        if gate.get("size") != args.size:
            raise SystemExit("correctness gate has a different size")
        passed = {key for key, row in gate_records(gate, args.size).items() if row["passed"]}
        fixtures = [item for item in fixtures if item["id"] in passed]
    if not fixtures:
        raise SystemExit("no upstream fixtures selected")
    sample_root = args.output.with_suffix("")
    sample_root.mkdir(parents=True, exist_ok=True)
    results: list[dict] = []
    if args.resume and args.output.is_file():
        previous = json.loads(args.output.read_text(encoding="utf-8"))
        if (type(previous.get("schema_version")) is not int or previous["schema_version"] != 1
                or previous.get("size") != args.size
                or previous.get("upstream_project") != str(args.upstream_project)):
            parser.error("resume output has a different schema, size or project")
        selected = {item["id"]: item for item in fixtures}
        seen = set()
        for item in previous["fixtures"]:
            key = item["fixture"]
            if key in seen:
                parser.error(f"duplicate result for {key}")
            seen.add(key)
            if key not in selected or item.get("status") != "equivalent":
                continue
            # Re-read the fields. Missing, stale or invalid pairs must run again.
            try:
                checked = compare_fields(selected[key], sample_root, args.size)
            except (OSError, KeyError, ValueError):
                continue
            if checked == item:
                results.append(checked)
    completed = {item["fixture"] for item in results}

    def checkpoint() -> None:
        order = {item["id"]: index for index, item in enumerate(fixtures)}
        document = {
            "schema_version": 1,
            "captured_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
            "upstream_project": str(args.upstream_project),
            "size": args.size,
            "fixtures_expected": len(fixtures),
            "fixtures_completed": len(results),
            "fixtures": sorted(
                results, key=lambda item: order.get(item["fixture"], len(order))
            ),
        }
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(document, indent=2, sort_keys=True) + "\n")

    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {
            pool.submit(
                probe_one, item, args.upstream_project, sample_root,
                args.timeout, args.size,
            ): item["id"]
            for item in fixtures if item["id"] not in completed
        }
        for future in concurrent.futures.as_completed(futures):
            results.append(future.result())
            checkpoint()
    checkpoint()
    print(args.output)
    return 0 if all(row["status"] == "equivalent" for row in results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
