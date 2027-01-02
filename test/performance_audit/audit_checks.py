"""Checks shared by the CPU timing scripts and their independent probes."""
from __future__ import annotations

from functools import cache
import math
from pathlib import Path
import struct
import tomllib

from validate_inventory import INVENTORY, measured_shapes


# Keep locally generated diagnostics separate from the frozen evidence.
WORK = Path(__file__).resolve().parents[2] / ".rust_test_logs" / "performance_audit"
MEASUREMENTS = (
    "setup", "field_sync", "fixed_rhs", "fixed_step", "fixed_solve",
    "fixed_solve_raw", "adaptive_solve", "dense_output", "result_copy",
)


def finite_number(value):
    return type(value) in (int, float) and math.isfinite(value)


@cache
def _shapes():
    with INVENTORY.open("rb") as stream:
        return measured_shapes(tomllib.load(stream))


def _reference(fixture, size):
    try:
        return _shapes()[fixture, size]
    except KeyError as exc:
        raise ValueError(f"no recorded dimensions for {fixture}/{size}") from exc


def read_complex_field(path: Path) -> list[complex]:
    data = path.read_bytes()
    if not data or len(data) % 16:
        raise ValueError(f"{path} has no complete ComplexF64 field")
    field = [complex(re, im) for re, im in struct.iter_unpack("=dd", data)]
    if not all(math.isfinite(abs(value)) for value in field):
        raise ValueError(f"{path} contains nonfinite field values")
    return field


def relative_error(actual: list[complex], expected: list[complex]) -> float:
    if not expected or len(actual) != len(expected):
        raise ValueError("expected matching nonempty fields")
    scale = max(map(abs, expected))
    if not math.isfinite(scale) or scale == 0:
        raise ValueError("expected a finite nonzero reference")
    # Scale before squaring. Giant free-space fields need bounded scratch space.
    denominator = math.fsum((abs(value) / scale)**2 for value in expected)
    numerator = math.fsum((abs(a - b) / scale)**2 for a, b in zip(actual, expected, strict=True))
    error = math.sqrt(numerator / denominator)
    if not math.isfinite(error):
        raise ValueError("nonfinite relative field error")
    return error


def check_sample(data: dict, destination: Path, **identity) -> None:
    for key, expected in identity.items():
        if data.get(key) != expected or isinstance(data[key], bool):
            raise ValueError(f"{destination} has wrong {key}")
    elapsed = data.get("elapsed_seconds")
    if not finite_number(elapsed) or elapsed <= 0:
        raise ValueError(f"invalid elapsed time in {destination}")
    if data.get("field_path") != str(destination) + ".field.bin":
        raise ValueError(f"incorrect field path in {destination}")
    length = data.get("field_length")
    shape = data.get("field_shape", [length])
    if (type(length) is not int or length <= 0 or not isinstance(shape, list) or not shape
            or any(type(n) is not int or n <= 0 for n in shape) or math.prod(shape) != length):
        raise ValueError(f"invalid field dimensions in {destination}")
    if not finite_number(data.get("field_norm")) or data["field_norm"] <= 0:
        raise ValueError(f"invalid field norm in {destination}")
    backend = data["backend"]
    if "config" in identity:
        if backend != "upstream":
            expected = "RustNativeStepper" if backend == "rust" else "PreconStepper"
            if not str(data.get("stepper_type")).startswith(f"Amalthea.RK45.{expected}{{"):
                raise ValueError(f"incorrect public stepper in {destination}")
        return
    reference = _reference(identity["fixture"], identity["size"])
    for key in ("field_shape", "input_field_shape"):
        if data.get(key) != reference["field_shape"] or any(type(n) is not int for n in data[key]):
            raise ValueError(f"wrong {key} in {destination}")
    for key in ("n_spectral", "n_time", "n_time_oversampled"):
        if type(data.get(key)) is not int or data[key] != reference[key]:
            raise ValueError(f"wrong {key} in {destination}")
    if backend == "rust" and (type(data.get("native_threads")) is not int
                              or data["native_threads"] != data["julia_threads"]):
        raise ValueError(f"incorrect native thread count in {destination}")
    repetitions = data.get("measurement_repetitions")
    accepted, rejected = data.get("accepted_steps"), data.get("rejected_steps")
    if (type(repetitions) is not int or repetitions <= 0
            or any(type(n) is not int or n < 0 for n in (accepted, rejected))):
        raise ValueError(f"invalid repetition or step counts in {destination}")
    kind = data["measurement"]
    if kind in ("setup", "field_sync", "fixed_rhs"):
        if accepted or rejected:
            raise ValueError(f"unexpected propagation in {destination}")
        return
    start, end = data.get("final_t"), data.get("final_tn")
    if (not accepted or not finite_number(start) or not finite_number(end)
            or not 0 <= start < end):
        raise ValueError(f"no accepted interval in {destination}")
    if (kind == "fixed_step" and accepted != repetitions) or (
            kind.startswith("fixed_") and rejected):
        raise ValueError(f"incomplete fixed steps in {destination}")


def sample_field(data: dict) -> list[complex]:
    path = Path(data["field_path"])
    if path.stat().st_size != 16 * data["field_length"]:
        raise ValueError(f"field length mismatch in {path}")
    return read_complex_field(path)


def gate_records(document: dict, size: str, *, historical=False) -> dict[str, dict]:
    """Validate new checkpoints and preserve the original frozen gate format."""
    version = document.get("schema_version")
    expected = 1 if historical else 2
    if document.get("size") != size or type(version) is not int or version != expected:
        raise ValueError("incorrect gate size or version")
    records = {}
    for item in document["results"]:
        key = item.get("fixture")
        if not key or key in records or type(item.get("passed")) is not bool:
            raise ValueError(f"missing, invalid or repeated result for {key!r}")
        if item["passed"]:
            check_gate_result(item, key, size, historical=historical)
        records[key] = item
    return records


def check_gate_result(row: dict, fixture: str, size: str, *, historical=False) -> None:
    if (row.get("fixture"), row.get("size"), row.get("backend")) != (fixture, size, "cpu"):
        raise ValueError(f"wrong fixture, size or backend for {fixture}")
    def number(key):
        value = row.get(key)
        if not finite_number(value) or value < 0:
            raise ValueError(f"missing or invalid {key} for {fixture}")
        return value
    length = number("field_length")
    if length < 1 or int(length) != length:
        raise ValueError("invalid field length")
    for check in ("single_step", "fixed_solve"):
        if number(check + "_relative_error") >= number(check + "_tolerance"):
            raise ValueError(f"{fixture} failed {check}")
    threshold = number("feature_effect_tolerance")
    if number("feature_effect_relative") <= threshold:
        raise ValueError(f"{fixture} lacks a measurable feature effect")
    if not historical:
        if length != _reference(fixture, size)["field_length"]:
            raise ValueError(f"wrong field length for {fixture}/{size}")
        if number("fixed_solve_relative_error") != max(
                number("accepted_relative_error"), number("requested_relative_error")):
            raise ValueError(f"{fixture} did not report the worst solve error")
        # Recompute the ceilings independently of the Julia emitter.
        if fixture == "modeavg_env_raman_sdo":
            limit = 1e-6
        elif fixture == "modal_real_tapered" or "zdependent" in fixture:
            limit = 1e-9
        elif "raman" in fixture:
            limit = 2e-7
        else:
            limit = 1e-10 if fixture.startswith("modal_") else 1e-12
        if number("single_step_tolerance") > limit:
            raise ValueError(f"{fixture} has an excessive step tolerance")
        if "shotnoise" not in fixture and threshold < 1e-8:
            raise ValueError(f"{fixture} has an insufficient control threshold")
        if number("fixed_solve_tolerance") > min(1e-6, threshold, number("feature_effect_relative") / 4):
            raise ValueError(f"{fixture} has an excessive solve tolerance")
        if number("native_separation") <= threshold:
            raise ValueError(f"{fixture} lacks a native feature effect")
