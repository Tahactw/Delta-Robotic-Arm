"""Static contract: control_log seed7/seed42 CSV (#521). Text only."""
import csv
import io
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "gazebo-dynamic" / "results"
HEADER = "t,q0,q1,q2,tau0,tau1,tau2,px,py,pz,suction,serr,closure_mm"


def check(text):
    errors = []
    lines = text.splitlines()
    if not lines or lines[0] != HEADER:
        return [f"header {lines[0] if lines else None!r}"]
    rows = list(csv.reader(io.StringIO(text)))[1:]
    if len(rows) <= 1000:
        errors.append(f"only {len(rows)} data rows")
    prev_t = None
    for i, row in enumerate(rows):
        if len(row) != 13:
            errors.append(f"row {i} has {len(row)} fields")
            break
        try:
            vals = [float(v) for v in row]
        except ValueError:
            errors.append(f"row {i} non-numeric")
            break
        if not all(math.isfinite(v) for v in vals):
            errors.append(f"row {i} non-finite")
            break
        if i == 0 and abs(vals[0] - 0.001) > 0.001:
            errors.append(f"first t {vals[0]} not near 0.001")
        if prev_t is not None and vals[0] <= prev_t:
            errors.append(f"t not strictly increasing at row {i}")
            break
        prev_t = vals[0]
        if vals[10] not in (0.0, 1.0):
            errors.append(f"suction {vals[10]} at row {i}")
            break
        if max(abs(vals[4]), abs(vals[5]), abs(vals[6])) > 1.40 + 1e-9:
            errors.append(f"torque over 1.40 cap at row {i}")
            break
    return errors


class TestControlLogCsvContract(unittest.TestCase):
    def test_contract(self):
        for name in ["control_log_seed7.csv", "control_log_seed42.csv"]:
            with self.subTest(name=name):
                self.assertEqual(check((RESULTS / name).read_text()), [])

    def test_mutations_fail(self):
        text = (RESULTS / "control_log_seed7.csv").read_text()
        self.assertTrue(check(text.replace("closure_mm", "closure", 1)))
        lines = text.splitlines()
        lines[1] = lines[1].replace("-0.29839", "-1.50", 1)
        self.assertTrue(check("\n".join(lines)))


if __name__ == "__main__":
    unittest.main()
