#!/usr/bin/env python3
"""Test whether modal equivalence loss scales with cubature stopping policy."""

from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import pathlib
import subprocess

from audit_checks import WORK, check_sample, relative_error, sample_field


HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]


# Kerr projection for a first-mode launch, divided by the first column.
# See README.md for the radial integral and independent quadrature checks.
PROJECTION_RATIOS = {
    "modal_real_scalar": (
        1.0, 0.47854228941890203, 0.022134603556455065, -0.0023723438196181627,
        0.0005840989255763611, -0.0002025334946029737, 8.571432655012528e-05, -4.143832060280274e-05,
    ),
    "modal_real_general_modes": (
        1.0, 0.1607441195895528, -0.30116987653796845, -0.019648056133470336,
        0.0032483208651704794, -0.0010148540517176223, 0.00041388021386637734, -0.00019743720804553955,
    ),
}


def compare_rhs(fixture: str, shape: list[int], julia: list[complex], rust: list[complex]) -> dict:
    """Separate an overall change in the first mode from projection errors."""
    if (len(shape) != 2 or shape[0] <= 0 or shape[1] not in (2, 4, 8)
            or len(julia) != shape[0] * shape[1] or len(rust) != len(julia)):
        raise ValueError(f"invalid modal field shape for {fixture}")
    frequencies, modes = shape
    ratios = PROJECTION_RATIOS[fixture][:modes]

    def projection_error(field):
        # Julia writes the entire spectrum of each mode contiguously.
        first = field[:frequencies]
        expected = [factor * value for factor in ratios for value in first]
        return relative_error(field, expected)

    return {
        "rhs_relative_error": relative_error(rust, julia),
        "first_mode_relative_error": relative_error(rust[:frequencies], julia[:frequencies]),
        "julia_projection_relative_error": projection_error(julia),
        "rust_projection_relative_error": projection_error(rust),
    }


def sample(
    fixture: str, size: str, backend: str, rtol: float, maxevals: int,
    destination: pathlib.Path, timeout: int,
) -> dict:
    env = os.environ.copy()
    env.update(
        {
            "JULIA_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
            "AMALTHEA_NATIVE_GPU": "off",
            "AMALTHEA_AUDIT_FFTW_MODE": "estimate",
            "AMALTHEA_AUDIT_MODAL_RTOL": str(rtol),
            "AMALTHEA_AUDIT_MODAL_MAXEVALS": str(maxevals),
        }
    )
    proc = subprocess.run(
        [
            "taskset", "-c", "2", "julia", "--startup-file=no", "--project",
            str(HERE / "run_sample.jl"), fixture, size, backend,
            "fixed_rhs", str(destination),
        ],
        cwd=ROOT, env=env, text=True, capture_output=True, timeout=timeout,
    )
    if proc.returncode:
        raise RuntimeError(f"{fixture}/{size}/{backend} failed:\n{proc.stderr}")
    result = json.loads(destination.read_text(encoding="utf-8"))
    check_sample(result, destination, fixture=fixture, size=size, backend=backend,
                 measurement="fixed_rhs", julia_threads=1)
    return result


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--timeout", type=int, default=1800)
    parser.add_argument(
        "--output", type=pathlib.Path,
        default=WORK / "modal-cubature-diagnostic.json",
    )
    args = parser.parse_args()
    sample_root = args.output.with_suffix("")
    sample_root.mkdir(parents=True, exist_ok=True)
    results = []
    for fixture in ("modal_real_scalar", "modal_real_general_modes"):
        for size in ("small", "medium", "large"):
            for rtol, maxevals in (
                (1e-3, 512), (1e-4, 1024), (1e-5, 4096), (1e-6, 16384),
            ):
                cell = {}
                for backend in ("julia", "rust"):
                    path = sample_root / (
                        f"{fixture}-{size}-rtol{rtol:g}-max{maxevals}-{backend}.json"
                    )
                    cell[backend] = sample(
                        fixture, size, backend, rtol, maxevals, path, args.timeout
                    )
                if cell["rust"]["field_shape"] != cell["julia"]["field_shape"]:
                    raise ValueError(f"shape mismatch for {fixture}/{size}")
                errors = compare_rhs(
                    fixture, cell["julia"]["field_shape"],
                    sample_field(cell["julia"]), sample_field(cell["rust"]),
                )
                results.append(
                    {
                        "fixture": fixture,
                        "size": size,
                        "rtol": rtol,
                        "maxevals": maxevals,
                        **errors,
                        "julia_seconds": cell["julia"]["elapsed_seconds"],
                        "rust_seconds": cell["rust"]["elapsed_seconds"],
                    }
                )
                args.output.parent.mkdir(parents=True, exist_ok=True)
                args.output.write_text(
                    json.dumps(
                        {
                            "schema_version": 1,
                            "captured_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
                            "results": results,
                        },
                        indent=2,
                        sort_keys=True,
                    ) + "\n",
                    encoding="utf-8",
                )
    print(args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
