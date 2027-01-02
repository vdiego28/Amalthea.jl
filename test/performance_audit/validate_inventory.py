#!/usr/bin/env python3
"""Validate the audit workload inventory before any benchmark consumes it."""

from __future__ import annotations

import argparse
import json
import math
import pathlib
import sys
import tomllib


HERE = pathlib.Path(__file__).resolve().parent
INVENTORY = HERE / "workloads.toml"
REQUIRED_GEOMETRIES = {"modeavg", "radial", "modal", "free"}
REQUIRED_GRIDS = {"real", "env"}
REQUIRED_SIZES = {"small", "medium", "large"}
TRANSVERSE_AXES = {"modeavg": (), "radial": ("Nr",), "modal": ("Nm",), "free": ("Ny", "Nx")}


def shape_errors(rows: list[dict], fixtures: dict[str, dict]) -> list[str]:
    errors = []
    expected = {(name, size) for name in fixtures for size in REQUIRED_SIZES}
    for row in rows:
        key = row["fixture"], row["size"]
        if key not in expected:
            errors.append(f"unexpected or duplicate shape {key}")
            continue
        expected.remove(key)
        shape = row["field_shape"]
        if (not isinstance(shape, list) or not shape
                or any(type(n) is not int or n <= 0 for n in shape)
                or any(type(row.get(k)) is not int for k in
                       ("field_length", "n_spectral", "n_time", "n_time_oversampled"))
                or math.prod(shape) != row["field_length"] or shape[0] != row["n_spectral"]
                or not 0 < row["n_time"] <= row["n_time_oversampled"]):
            errors.append(f"invalid dimensions for {key}")
            continue
        spec = fixtures[row["fixture"]]
        try:
            axes = TRANSVERSE_AXES[spec["geometry"]]
            labels = spec["sizes"][row["size"]].split(",")
            sizes = dict(label.split("=") for label in labels)
            transverse = [int(sizes[axis]) for axis in axes]
        except (KeyError, ValueError):
            errors.append(f"invalid size labels for {key}")
            continue
        if shape[1:] != transverse:
            errors.append(f"wrong transverse axes {axes} for {key}")
        # The real fixtures use an rFFT with 2x oversampling. These
        # envelope fixtures use an unpadded complex FFT.
        nt = row["n_time"]
        fft = {"real": (nt // 2 + 1, 2 * nt), "env": (nt, nt)}
        if (row["n_spectral"], row["n_time_oversampled"]) != fft.get(spec["grid"]):
            errors.append(f"wrong FFT dimensions for {key}")
    if expected:
        errors.append(f"missing shapes for {sorted(expected)}")
    return errors


def measured_shapes(data: dict, path: pathlib.Path | None = None) -> dict[tuple[str, str], dict]:
    """Index a complete inventory after checking identities and grid layout."""
    if path is None:
        path = HERE / data["realized_shape_inventory"]
    rows = [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines()]
    fixtures = {f["id"]: f for f in data["fixture"]}
    if len(fixtures) != len(data["fixture"]):
        raise ValueError("duplicate workload identity")
    errors = shape_errors(rows, fixtures)
    if errors:
        raise ValueError("\n".join(errors))
    return {(r["fixture"], r["size"]): r for r in rows}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--observed", type=pathlib.Path,
                        help="compare a fresh describe_fixtures.jl inventory to the frozen rows")
    args = parser.parse_args()
    with INVENTORY.open("rb") as stream:
        data = tomllib.load(stream)
    fixtures = data.get("fixture", [])
    errors: list[str] = []
    ids: set[str] = set()
    covered_geometries: set[str] = set()
    covered_grids: set[str] = set()
    covered_features: set[str] = set()

    for fixture in fixtures:
        fixture_id = fixture.get("id")
        if not fixture_id or fixture_id in ids:
            errors.append(f"missing or duplicate fixture id: {fixture_id!r}")
        ids.add(fixture_id)
        geometry = fixture.get("geometry")
        grid = fixture.get("grid")
        covered_geometries.add(geometry)
        covered_grids.add(grid)
        covered_features.update(fixture.get("features", []))
        if set(fixture.get("sizes", {})) != REQUIRED_SIZES:
            errors.append(f"{fixture_id}: sizes must be small/medium/large")
        if fixture.get("upstream") not in {"required", "unavailable", "probe"}:
            errors.append(f"{fixture_id}: invalid upstream classification")
        if not fixture.get("oracle_test"):
            errors.append(f"{fixture_id}: missing oracle_test provenance")
        else:
            for relative in fixture["oracle_test"].split(";"):
                path = HERE.parents[1] / relative.strip()
                if not path.is_file():
                    errors.append(f"{fixture_id}: oracle-test path does not exist: {relative.strip()}")
        if not fixture.get("guard_basis"):
            errors.append(f"{fixture_id}: missing guard_basis provenance")

    try:
        reference = measured_shapes(data)
        if args.observed is not None:
            if args.observed.samefile(HERE / data["realized_shape_inventory"]):
                raise ValueError("the observed inventory must be a separate file")
            actual = measured_shapes(data, args.observed)
            for key, expected in reference.items():
                if actual[key] != expected:
                    errors.append(f"{key}: measured shape differs from the frozen inventory")
    except (KeyError, ValueError, OSError) as exc:
        errors.append(str(exc))
    if covered_geometries != REQUIRED_GEOMETRIES:
        errors.append(f"geometry coverage is {covered_geometries}, expected {REQUIRED_GEOMETRIES}")
    if covered_grids != REQUIRED_GRIDS:
        errors.append(f"grid coverage is {covered_grids}, expected {REQUIRED_GRIDS}")

    required_features = {
        "kerr",
        "ppt",
        "adk",
        "raman_sdo",
        "raman_rotational",
        "raman_sio2",
        "thg_true",
        "thg_false",
        "npol_1",
        "npol_2",
        "full_false",
        "full_true",
        "shotnoise",
        "mixture",
        "z_dependent",
        "wrapper_modes",
    }
    missing = required_features - covered_features
    if missing:
        errors.append(f"missing required feature classes: {sorted(missing)}")

    if errors:
        for error in errors:
            print(f"ERROR: {error}", file=sys.stderr)
        return 1
    print(
        f"validated {len(fixtures)} fixtures; "
        f"geometries={sorted(covered_geometries)} grids={sorted(covered_grids)}"
    )
    if args.observed is not None:
        print(f"matched all {len(reference)} observed shapes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
