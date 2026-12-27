"""Static contract: pid_pd_metrics.csv vs pid_vs_pd.json parity (#760)."""
import csv
import io
import json
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CSV = ROOT / "octave-pid-a" / "graphs-A3" / "pid_pd_metrics.csv"
JSON = ROOT / "gazebo-dynamic" / "results" / "pid_pd" / "pid_vs_pd.json"


def check(csv_text, json_text):
    errors = []
    lines = csv_text.splitlines()
    if not lines or lines[0] != "metric,pid_ki1.2,pd_ki0":
        return [f"header {lines[0] if lines else None!r}"]
    data = json.loads(json_text)
    rows = list(csv.DictReader(io.StringIO(csv_text)))
    if len(rows) != 10:
        errors.append(f"rows {len(rows)} != 10")
    for row in rows:
        metric = row["metric"]
        for col, layer in [("pid_ki1.2", "pid"), ("pd_ki0", "pd")]:
            ref = data[layer].get(metric, "missing")
            if row[col] == "None":
                if ref is not None:
                    errors.append(f"{metric}.{col} None != json {ref}")
                continue
            try:
                value = float(row[col])
            except ValueError:
                errors.append(f"{metric}.{col} non-numeric")
                continue
            if not math.isfinite(value) or ref == "missing" or \
                    abs(value - ref) > 1e-12:
                errors.append(f"{metric}.{col} {value} != json {ref}")
    anchors = {r["metric"]: r for r in rows}
    if abs(float(anchors["error_rms_rad"]["pid_ki1.2"]) - 0.0250059) > 1e-6:
        errors.append("PID error_rms anchor drift")
    if abs(float(anchors["error_rms_rad"]["pd_ki0"]) - 0.0265816) > 1e-6:
        errors.append("PD error_rms anchor drift")
    return errors


class TestPidPdMetricsParityContract(unittest.TestCase):
    def setUp(self):
        self.csv = CSV.read_text()
        self.json = JSON.read_text()

    def test_contract(self):
        self.assertEqual(check(self.csv, self.json), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.csv.replace("0.025005909015299425",
                                               "0.025105909015299425"),
                              self.json))
        self.assertTrue(check(self.csv.replace("pid_ki1.2", "pid"), self.json))


if __name__ == "__main__":
    unittest.main()
