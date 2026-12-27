"""Static contract: pid_pd_metrics.csv vs pid_vs_pd.json parity (#760)."""
import csv
import io
import json
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CSV_FILE = ROOT / "octave-pid-a" / "graphs-A3" / "pid_pd_metrics.csv"
JSON_FILE = (ROOT / "gazebo-dynamic" / "results" / "pid_pd"
             / "pid_vs_pd.json")
HEADER = ["metric", "pid_ki1.2", "pd_ki0"]
METRICS = [
    "error_rms_rad", "error_mean_abs_rad", "error_max_abs_rad",
    "error_final_rad", "torque_rms_nm", "torque_peak_nm",
    "torque_integral_abs_nm_s", "saturation_percent",
    "settling_time_s", "overshoot_percent",
]
ANCHORS = {"error_rms_rad": (0.0250059, 0.0265816)}


def check(csv_text, json_text):
    errors = []
    rows = list(csv.reader(io.StringIO(csv_text)))
    if not rows or rows[0] != HEADER:
        errors.append(f"header {rows[0] if rows else None}")
        return errors
    data = {r[0]: r[1:] for r in rows[1:] if r}
    if list(data) != METRICS:
        errors.append(f"metrics {list(data)}")
    try:
        doc = json.loads(json_text)
    except ValueError as exc:
        return errors + [f"json parse {exc}"]
    for key in ("pid", "pd"):
        if doc.get(key, {}).get("samples") != 3001:
            errors.append(f"{key} samples {doc.get(key, {}).get('samples')}")
    if "not Gazebo-measured" not in doc.get("note", ""):
        errors.append("note missing not Gazebo-measured")
    for metric in METRICS:
        if metric not in data:
            continue
        for idx, key in enumerate(("pid", "pd")):
            cell = data[metric][idx]
            value = doc[key][metric]
            if value is None:
                if cell != "None":
                    errors.append(f"{metric}/{key} {cell!r} != None")
                continue
            try:
                number = float(cell)
            except ValueError:
                errors.append(f"{metric}/{key} not numeric {cell!r}")
                continue
            if not math.isfinite(number):
                errors.append(f"{metric}/{key} not finite")
            if not math.isclose(number, value, rel_tol=0, abs_tol=1e-12):
                errors.append(f"{metric}/{key} {number} != {value}")
    for metric, (pid_anchor, pd_anchor) in ANCHORS.items():
        if metric in data:
            if abs(float(data[metric][0]) - pid_anchor) > 5e-8:
                errors.append(f"{metric} pid anchor {data[metric][0]}")
            if abs(float(data[metric][1]) - pd_anchor) > 5e-8:
                errors.append(f"{metric} pd anchor {data[metric][1]}")
    return errors


class TestPidPdMetricsParityContract(unittest.TestCase):
    def setUp(self):
        self.csv_text = CSV_FILE.read_text()
        self.json_text = JSON_FILE.read_text()

    def test_contract(self):
        self.assertEqual(check(self.csv_text, self.json_text), [])

    def test_mutations_fail(self):
        self.assertTrue(check(
            self.csv_text.replace("0.025005909015299425", "0.0251"),
            self.json_text))
        self.assertTrue(check(
            self.csv_text.replace("metric,pid_ki1.2,pd_ki0",
                                  "metric,pid,pd"),
            self.json_text))
        self.assertTrue(check(
            self.csv_text,
            self.json_text.replace("0.02658156040152737", "0.0266")))


if __name__ == "__main__":
    unittest.main()
