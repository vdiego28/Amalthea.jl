#!/usr/bin/env python3
"""Combine converged audit matrices into report-ready machine data."""

from __future__ import annotations

import argparse
import json
import math
import pathlib
import tomllib

from audit_checks import MEASUREMENTS, WORK, finite_number


HERE = pathlib.Path(__file__).resolve().parent
with (HERE / "workloads.toml").open("rb") as inventory_file:
    INVENTORY = {
        item["id"]: item for item in tomllib.load(inventory_file)["fixture"]
    }


def geometric_mean(values: list[float]) -> float | None:
    return math.exp(sum(math.log(value) for value in values) / len(values)) if values else None


def load_matrix(path: pathlib.Path) -> dict:
    data = json.loads(path.read_text(encoding="utf-8"))
    if (type(data.get("schema_version")) is not int or data["schema_version"] not in (1, 2)
            or type(data.get("include_upstream", False)) is not bool):
        raise ValueError(f"unsupported schema in {path}")
    if (data.get("size") not in ("small", "medium", "large")
            or data.get("measurement") not in MEASUREMENTS
            or type(data.get("threads")) is not int or data["threads"] < 1):
        raise ValueError(f"invalid workload parameters in {path}")
    cells = data["cells"]
    identities = {(row["fixture"], row["backend"]) for row in cells}
    backends = {"julia", "rust"}
    if data.get("include_upstream"):
        backends.add("upstream")
    fixtures = {name for name, _ in identities}
    expected = {(name, backend) for name in fixtures for backend in backends}
    if (not cells or len(identities) != len(cells) or not fixtures <= INVENTORY.keys()
            or identities != expected):
        raise ValueError(f"incomplete or duplicate timing cells in {path}")
    comparisons = data["correctness"]
    compared = {(row["fixture"], row["backend"]) for row in comparisons}
    if (len(compared) != len(comparisons)
            or compared != {key for key in expected if key[1] != "julia"}):
        raise ValueError(f"missing or duplicate numerical checks in {path}")
    for item in comparisons:
        if (item["passed"] is not True or not finite_number(item["relative_error"])
                or not finite_number(item["tolerance"])
                or not 0 <= item["relative_error"] < item["tolerance"]):
            raise ValueError(f"post-timing correctness failure in {path}: {item}")
        # Early archives and upstream pairs lack both source fields.
        field_key = "timed_batch_final_field_relative_error"
        if "source" not in item and field_key not in item:
            continue
        observed = item.get(field_key)
        if not finite_number(observed) or observed < 0:
            raise ValueError(f"invalid batch field error in {path}")
        if item.get("source") == "final-timed-sample-field":
            if observed != item["relative_error"]:
                raise ValueError(f"inconsistent final field comparison in {path}")
        elif not (data["measurement"] == "fixed_rhs" and item["backend"] == "rust"
                  and item.get("source") in ("current-strict-single-step-gate",
                                             "frozen-strict-single-step-gate")):
            raise ValueError(f"unexpected numerical reference in {path}")
    for item in cells:
        if (type(item["samples"]) is not int or item["samples"] < 10
                or not all(finite_number(item[key]) for key in
                           ("median_seconds", "relative_mad", "bootstrap_ci_half_width_relative"))
                or item["median_seconds"] <= 0
                or not 0 <= item["relative_mad"] <= 0.03
                or not 0 <= item["bootstrap_ci_half_width_relative"] <= 0.05):
            raise ValueError(f"non-converged or invalid timing cell in {path}: {item}")
    return data


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("matrix", nargs="+", type=pathlib.Path)
    parser.add_argument(
        "--output", type=pathlib.Path,
        default=WORK / "matrix-analysis.json",
    )
    args = parser.parse_args()

    rows = []
    seen = set()
    for path in args.matrix:
        matrix = load_matrix(path)
        by_cell = {
            (cell["fixture"], cell["backend"]): cell for cell in matrix["cells"]
        }
        fixtures = sorted({fixture for fixture, _ in by_cell})
        for fixture in fixtures:
            key = matrix["measurement"], matrix["size"], matrix["threads"], fixture
            if key in seen:
                raise ValueError(f"duplicate workload {key} in {path}")
            seen.add(key)
            julia = by_cell[(fixture, "julia")]
            rust = by_cell[(fixture, "rust")]
            meta = INVENTORY[fixture]
            row = {
                "fixture": fixture,
                "geometry": meta["geometry"],
                "grid": meta["grid"],
                "features": meta["features"],
                "size": matrix["size"],
                "measurement": matrix["measurement"],
                "threads": matrix["threads"],
                "julia_seconds": julia["median_seconds"],
                "rust_seconds": rust["median_seconds"],
                "rust_speedup_over_julia": julia["median_seconds"] / rust["median_seconds"],
                "julia_samples": julia["samples"],
                "rust_samples": rust["samples"],
                "julia_relative_mad": julia["relative_mad"],
                "rust_relative_mad": rust["relative_mad"],
                "julia_ci_half_width_relative": julia["bootstrap_ci_half_width_relative"],
                "rust_ci_half_width_relative": rust["bootstrap_ci_half_width_relative"],
                "rust_allocated_bytes": rust["allocated_bytes_median"],
                "julia_allocated_bytes": julia["allocated_bytes_median"],
                "rust_peak_rss_bytes": rust["peak_rss_bytes_median"],
                "julia_peak_rss_bytes": julia["peak_rss_bytes_median"],
                "rust_steps": rust["accepted_steps"],
                "julia_steps": julia["accepted_steps"],
                "rust_rejected_steps": rust["rejected_steps"],
                "julia_rejected_steps": julia["rejected_steps"],
                "source": str(path),
            }
            if (fixture, "upstream") in by_cell:
                upstream = by_cell[(fixture, "upstream")]
                row.update(
                    {
                        "upstream_seconds": upstream["median_seconds"],
                        "rust_speedup_over_upstream": upstream["median_seconds"] / rust["median_seconds"],
                        "julia_speedup_over_upstream": upstream["median_seconds"] / julia["median_seconds"],
                        "upstream_steps": upstream["accepted_steps"],
                        "upstream_rejected_steps": upstream["rejected_steps"],
                    }
                )
            rows.append(row)

    adaptive = [row for row in rows if row["measurement"] == "adaptive_solve"]
    representative = [row for row in adaptive if row["size"] in ("medium", "large")]
    regressions = [row for row in adaptive if row["rust_speedup_over_julia"] < 0.95]
    by_branch = {}
    for geometry in ("modeavg", "radial", "modal", "free"):
        branch_rows = [row for row in representative if row["geometry"] == geometry]
        by_branch[geometry] = {
            "cells": len(branch_rows),
            "geometric_mean_speedup": geometric_mean(
                [row["rust_speedup_over_julia"] for row in branch_rows]
            ),
            "minimum_speedup": min(
                (row["rust_speedup_over_julia"] for row in branch_rows),
                default=None,
            ),
        }

    result = {
        "schema_version": 2,
        "rows": rows,
        "adaptive_summary": {
            "medium_large_cells": len(representative),
            "geometric_mean_speedup": geometric_mean(
                [row["rust_speedup_over_julia"] for row in representative]
            ),
            "regressions_over_five_percent": regressions,
            "by_geometry": by_branch,
        },
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
