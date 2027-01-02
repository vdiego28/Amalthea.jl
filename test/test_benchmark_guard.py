import math
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

with patch.object(sys, "path", [str(Path(__file__).resolve().parent), *sys.path]):
    from benchmark_guard import compare


def result(value):
    return [{"name": "native", "unit": "ms/step", "value": value}]


class BenchmarkGuard(unittest.TestCase):
    def test_threshold(self):
        self.assertEqual(compare(result(2), result(3)), 1.5)
        self.assertEqual(compare(result(2), result(1)), 0.5)
        with self.assertRaisesRegex(ValueError, "exceeds"):
            compare(result(1), result(math.nextafter(1.5, math.inf)))
        with self.assertRaisesRegex(ValueError, "exceeds"):
            compare(result(1.474506), result(2.620358))

    def test_invalid_measurements(self):
        for bad in ([], [{}], result(1) * 2, result(0), result(-1), result(True),
                    result(float("nan")), result(float("inf")), result("1")):
            for before, after in ((bad, result(1)), (result(1), bad)):
                with self.subTest(before=before, after=after), self.assertRaises(ValueError):
                    compare(before, after)

    def test_same_metric(self):
        for name in (True, 1, "  "):
            bad = result(1)
            bad[0]["name"] = name
            with self.subTest(name=name), self.assertRaises(ValueError):
                compare(bad, bad)
        for key in ("name", "unit"):
            changed = result(1)
            changed[0][key] = "different"
            with self.assertRaises(ValueError):
                compare(result(1), changed)


if __name__ == "__main__":
    unittest.main()
