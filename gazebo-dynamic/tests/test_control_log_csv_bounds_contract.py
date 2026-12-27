"""Static contract: results/control_log.csv bounds (#761)."""
import csv
import io
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FILE = ROOT / "gazebo-dynamic" / "results" / "control_log.csv"
HEADER = ["t", "q0", "q1", "q2", "tau0", "tau1", "tau2",
          "px", "py", "pz", "suction", "serr", "closure_mm"]
TORQUE_CAP = 1.40
ROW_COUNT = 3142


def check(text):
    errors = []
    rows = list(csv.reader(io.StringIO(text)))
    if not rows or rows[0] != HEADER:
        return [f"header {rows[0] if rows else None}"]
    data = rows[1:]
    if len(data) != ROW_COUNT:
        errors.append(f"row count {len(data)}")
    prev_t = None
    for i, row in enumerate(data):
        if len(row) != len(HEADER):
            errors.append(f"row {i} width {len(row)}")
            break
        try:
            values = [float(c) for c in row]
        except ValueError:
            errors.append(f"row {i} non-numeric {row}")
            break
        if not all(math.isfinite(v) for v in values):
            errors.append(f"row {i} non-finite")
            break
        record = dict(zip(HEADER, values))
        if prev_t is not None and not record["t"] > prev_t:
            errors.append(f"row {i} t not strictly increasing")
            break
        prev_t = record["t"]
        for joint in ("tau0", "tau1", "tau2"):
            if abs(record[joint]) > TORQUE_CAP + 1e-9:
                errors.append(f"row {i} {joint} {record[joint]} over cap")
        if record["suction"] not in (0.0, 1.0):
            errors.append(f"row {i} suction {record['suction']}")
        if record["closure_mm"] < 0:
            errors.append(f"row {i} closure_mm {record['closure_mm']}")
        if errors:
            break
    if data:
        if float(data[0][0]) != 0.001:
            errors.append(f"first t {data[0][0]}")
        if float(data[-1][0]) != 33.542:
            errors.append(f"last t {data[-1][0]}")
    return errors


class TestControlLogCsvContract(unittest.TestCase):
    def setUp(self):
        self.text = FILE.read_text()

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.text.replace(
            "t,q0,q1,q2", "t,q0,q1", 1)))
        lines = self.text.splitlines()
        cells = lines[1].split(",")
        cells[4] = "1.41"  # tau0 over the 1.40 N*m cap
        lines[1] = ",".join(cells)
        self.assertTrue(check("\n".join(lines)))
        cells = lines[1].split(",")
        cells[10] = "2"  # suction outside {0, 1}
        lines[1] = ",".join(cells)
        self.assertTrue(check("\n".join(lines)))


if __name__ == "__main__":
    unittest.main()
