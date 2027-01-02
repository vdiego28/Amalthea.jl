#!/usr/bin/env python3
"""Run every currently implemented audit fixture correctness gate."""

from __future__ import annotations

import argparse
import concurrent.futures
import datetime as dt
import json
import os
import pathlib
import subprocess
import tomllib

from audit_checks import WORK, check_gate_result, gate_records


HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CHECKER = HERE / "check_fixture.jl"
with (HERE / "workloads.toml").open("rb") as inventory_file:
    FIXTURES = tuple(
        fixture["id"] for fixture in tomllib.load(inventory_file)["fixture"]
    )


def run_one(fixture: str, size: str, timeout: int) -> dict:
    env = os.environ.copy()
    env.update(
        {
            "JULIA_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "AMALTHEA_NATIVE_GPU": "off",
            "AMALTHEA_USE_RUST_CUDA_NATIVE": "0",
            "AMALTHEA_NATIVE_FFTW_WISDOM": "0",
            "AMALTHEA_AUDIT_FFTW_MODE": "estimate",
        }
    )
    command = [
        "julia",
        "--startup-file=no",
        "--project",
        str(CHECKER),
        fixture,
        size,
    ]
    try:
        proc = subprocess.run(
            command, cwd=ROOT, env=env, text=True, capture_output=True,
            timeout=timeout,
        )
    except subprocess.TimeoutExpired as exc:
        return {
            "fixture": fixture,
            "passed": False,
            "returncode": None,
            "stdout": (exc.stdout.decode(errors="replace") if isinstance(exc.stdout, bytes)
                       else exc.stdout or ""),
            "stderr": f"timed out after {timeout} seconds",
        }
    if proc.returncode:
        return {
            "fixture": fixture,
            "passed": False,
            "returncode": proc.returncode,
            "stdout": proc.stdout,
            "stderr": proc.stderr,
        }
    strings = {"fixture", "backend", "size"}
    numbers = {"field_length", "single_step_relative_error", "single_step_tolerance",
               "fixed_solve_relative_error", "fixed_solve_tolerance", "feature_effect_relative",
               "feature_effect_tolerance", "native_separation", "accepted_relative_error",
               "requested_relative_error"}
    parsed = {}
    try:
        for line in proc.stdout.splitlines():
            key, sep, value = line.partition("=")
            if not sep or key not in strings | numbers:
                continue
            if key in parsed:
                raise ValueError(f"duplicate measurement {key}")
            parsed[key] = value if key in strings else float(value)
        check_gate_result(parsed, fixture, size)
    except ValueError as error:
        return {"fixture": fixture, "passed": False, "returncode": proc.returncode,
                "stdout": proc.stdout, "stderr": f"{proc.stderr}\n{error}"}
    return parsed | {"passed": True}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--size", choices=("small", "medium", "large"), default="small")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--timeout", type=int, default=600)
    parser.add_argument("--fixture", action="append", choices=FIXTURES)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument(
        "--output",
        type=pathlib.Path,
        help="defaults to .rust_test_logs/performance_audit/correctness-SIZE.json",
    )
    args = parser.parse_args()
    args.output = args.output or WORK / f"correctness-{args.size}.json"
    selected = tuple(args.fixture or FIXTURES)
    if len(set(selected)) != len(selected):
        parser.error("duplicate fixture selection")
    if min(args.workers, args.timeout) <= 0:
        parser.error("workers and timeout must be positive")

    def checkpoint(results: list[dict]) -> None:
        document = {
            "schema_version": 2,
            "captured_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
            "size": args.size,
            "fixtures_expected": len(selected),
            "fixtures_completed": len(results),
            "fixtures_passed": sum(bool(result["passed"]) for result in results),
            "results": sorted(results, key=lambda item: selected.index(item["fixture"])),
        }
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(
            json.dumps(document, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )

    results: list[dict] = []
    if args.resume and args.output.is_file():
        previous = json.loads(args.output.read_text(encoding="utf-8"))
        if previous.get("schema_version") != 2:
            raise SystemExit("only current correctness reports can be resumed")
        validated = gate_records(previous, args.size)
        results = [item for key, item in validated.items() if key in selected and item["passed"]]
    completed = {item["fixture"] for item in results}
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {
            pool.submit(run_one, fixture, args.size, args.timeout): fixture
            for fixture in selected if fixture not in completed
        }
        for future in concurrent.futures.as_completed(futures):
            results.append(future.result())
            checkpoint(results)
    checkpoint(results)
    document = json.loads(args.output.read_text(encoding="utf-8"))
    print(args.output)
    checked = gate_records(document, args.size)
    return 0 if set(checked) == set(selected) and all(r["passed"] for r in checked.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
