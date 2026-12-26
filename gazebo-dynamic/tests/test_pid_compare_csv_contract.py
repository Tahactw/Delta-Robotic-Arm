"""Static contract: pid_compare.csv header/rows vs json (#580)."""
import csv
import io
import json
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "gazebo-dynamic" / "results"
HEADER = ("case,overshoot_pct,settling_s,ss_error_mrad,rms_error_mrad,"
          "peak_torque_nm,rms_torque_nm,saturation_pct")
CASES = ["PD_payload0.0", "PD_payload0.05", "PID_payload0.0", "PID_payload0.05"]


def check(csv_text, json_text):
    errors = []
    lines = csv_text.splitlines()
    if not lines or lines[0] != HEADER:
        return [f"header {lines[0] if lines else None!r}"]
    rows = list(csv.DictReader(io.StringIO(csv_text)))
    if [r["case"] for r in rows] != CASES:
        errors.append(f"cases {[r['case'] for r in rows]}")
    bench = json.loads(json_text).get("bench_step", {})
    for row in rows:
        ref = bench.get(row["case"], {})
        for key in HEADER.split(",")[1:]:
            try:
                value = float(row[key])
            except ValueError:
                errors.append(f"{row['case']}.{key} non-numeric")
                continue
            if not math.isfinite(value):
                errors.append(f"{row['case']}.{key} non-finite")
            elif key in ref and abs(value - round(ref[key], 4)) > 5e-5:
                errors.append(f"{row['case']}.{key} {value} != json {ref[key]}")
        if float(row["peak_torque_nm"]) > 1.40 + 1e-9:
            errors.append(f"{row['case']} peak over cap")
    return errors


class TestPidCompareCsvContract(unittest.TestCase):
    def setUp(self):
        self.csv = (RESULTS / "pid_compare.csv").read_text()
        self.json = (RESULTS / "pid_compare.json").read_text()

    def test_contract(self):
        self.assertEqual(check(self.csv, self.json), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.csv.replace("1.1996", "1.2996"), self.json))
        self.assertTrue(check(self.csv.replace("overshoot_pct", "overshoot"),
                              self.json))


if __name__ == "__main__":
    unittest.main()
