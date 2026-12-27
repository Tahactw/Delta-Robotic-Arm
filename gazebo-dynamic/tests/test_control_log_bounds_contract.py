"""Static contract: results/control_log.csv torque-cap/bounds (#761)."""
import csv
import io
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FILE = ROOT / "gazebo-dynamic" / "results" / "control_log.csv"
HEADER = "t,q0,q1,q2,tau0,tau1,tau2,px,py,pz,suction,serr,closure_mm"


def check(text):
    errors = []
    lines = text.splitlines()
    if not lines or lines[0] != HEADER:
        return [f"header {lines[0] if lines else None!r}"]
    rows = list(csv.reader(io.StringIO(text)))[1:]
    if len(rows) <= 1000:
        errors.append(f"rows {len(rows)}")
    prev = None
    for i, row in enumerate(rows):
        if len(row) != 13:
            errors.append(f"row {i} fields {len(row)}")
            break
        try:
            vals = [float(v) for v in row]
        except ValueError:
            errors.append(f"row {i} non-numeric")
            break
        if not all(math.isfinite(v) for v in vals):
            errors.append(f"row {i} non-finite")
            break
        if prev is not None and vals[0] <= prev:
            errors.append(f"t not increasing row {i}")
            break
        prev = vals[0]
        if max(abs(vals[4]), abs(vals[5]), abs(vals[6])) > 1.40 + 1e-9:
            errors.append(f"torque over cap row {i}")
            break
        if vals[10] not in (0.0, 1.0):
            errors.append(f"suction row {i}")
            break
        if vals[12] < 0:
            errors.append(f"closure_mm negative row {i}")
            break
    return errors


class TestControlLogBoundsContract(unittest.TestCase):
    def setUp(self):
        self.text = FILE.read_text()

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        lines = self.text.splitlines()
        lines[1] = lines[1].replace("-0.29839", "-1.50", 1)
        self.assertTrue(check("\n".join(lines)))
        self.assertTrue(check(self.text.replace("closure_mm", "closure", 1)))


if __name__ == "__main__":
    unittest.main()
