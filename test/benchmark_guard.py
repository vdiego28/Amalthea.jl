"""Compare two native benchmark results from one runner."""
import json
import math
from pathlib import Path
import sys


def measurement(records):
    if not isinstance(records, list) or len(records) != 1 or not isinstance(records[0], dict):
        raise ValueError("expected one benchmark record")
    record = records[0]
    value = record.get("value")
    name = record.get("name")
    if record.get("unit") != "ms/step" or not isinstance(name, str) or not name.strip():
        raise ValueError("missing benchmark name or wrong unit")
    if type(value) not in (int, float) or not math.isfinite(value) or value <= 0:
        raise ValueError("invalid step time")
    return name, value


def compare(before, after):
    name, old = measurement(before)
    current, new = measurement(after)
    if name != current:
        raise ValueError("different benchmark workloads")
    ratio = new / old
    if ratio > 1.50:
        raise ValueError(f"{name}: {old} -> {new} ms/step exceeds 1.50x ({ratio:.6f}x)")
    return ratio


if __name__ == "__main__":
    previous, current = (json.loads(Path(path).read_text()) for path in sys.argv[1:])
    print(f"Same-runner native time ratio: {compare(previous, current):.6f}x")
