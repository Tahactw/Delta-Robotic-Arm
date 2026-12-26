"""Static contract for octave-pid-b/04-metrics-A19.md (#379).

Read-only: parses the metrics markdown and existing JSON data only.
No Octave execution, no Gazebo/simulation, no dynamics change.
"""
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
METRICS = ROOT / "octave-pid-b" / "04-metrics-A19.md"
RESULTS = ROOT / "gazebo-dynamic" / "results"

# Leader Octave evidence, Issue #194 comment 8097873181 (exact values).
OCTAVE = {
    "seed7_rms": "0.261871", "seed42_rms": "0.266006",
    "peak": "1.40 / 1.40",
    "seed7_sat": "0.901761", "seed42_sat": "0.867174",
    "seed7_closure": "0.274808 / 2.704360",
    "seed42_closure": "0.279714 / 2.901520",
}
NOT_MEASURED = [
    "Tracking error RMS/final | PID | seed 7 / 42 | not-measured",
    "Settling time / overshoot | PID | seed 7 / 42 | not-measured",
    "All measured metrics | PD (ki=0) | any seed | not-measured",
    "PD measured: `not-measured`",
    "payload on/off split: `not-measured`",
    "not-measured (null",
]


def errors(text, seed7, seed42, analytic):
    errs = []
    for run, seed in ((seed7, 7), (seed42, 42)):
        if run.get("seed") != seed:
            errs.append(f"run_result seed mismatch: {seed}")
        if run.get("sorted") != 6 or run.get("verified") != 6 or run.get("cubes") != 6:
            errs.append(f"seed{seed} sorted/verified/cubes not 6/6/6")
        if f"| seed {seed} | 6 / 6 |" not in text:
            errs.append(f"seed{seed} 6/6 row missing")
        sim = f"{run.get('sim_time', 0):.2f}"
        if f"| seed {seed} | {sim} | s |" not in text:
            errs.append(f"seed{seed} sim_time row missing: {sim}")
    for key, value in OCTAVE.items():
        if value not in text:
            errs.append(f"Octave evidence value missing ({key}): {value}")
    if "8097873181" not in text:
        errs.append("leader Octave evidence comment not cited")
    # Analytic rows trace to pid_vs_pd.json and stay labelled.
    if "NOT Gazebo-measured" not in text:
        errs.append("analytic section not labelled NOT Gazebo-measured")
    if "not Gazebo-measured" not in analytic.get("note", ""):
        errs.append("pid_vs_pd.json note lost not-Gazebo-measured label")
    for ctrl in ("pd", "pid"):
        data = analytic.get(ctrl, {})
        if data.get("settling_time_s") is not None:
            errs.append(f"{ctrl} analytic settling_time_s not null")
        for field in ("error_rms_rad", "error_mean_abs_rad",
                      "error_final_rad", "torque_rms_nm"):
            shown = f"{data.get(field, 0):.6f}".rstrip("0").rstrip(".")
            if shown not in text and f"{data.get(field, 0):.6f}" not in text:
                errs.append(f"analytic {ctrl}.{field}={shown} not in table")
    for lit in NOT_MEASURED:
        if lit not in text:
            errs.append(f"not-measured marker missing: {lit}")
    return errs


class OctaveMetricsA19Contract(unittest.TestCase):
    def setUp(self):
        self.text = METRICS.read_text()
        self.seed7 = json.loads((RESULTS / "run_result_seed7.json").read_text())
        self.seed42 = json.loads((RESULTS / "run_result_seed42.json").read_text())
        self.analytic = json.loads(
            (RESULTS / "pid_pd" / "pid_vs_pd.json").read_text())

    def check(self, text):
        return errors(text, self.seed7, self.seed42, self.analytic)

    def test_contract(self):
        self.assertEqual(self.check(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(self.check(self.text.replace("0.261871", "0.300000")))
        self.assertTrue(self.check(self.text.replace("33.55", "30.00")))
        self.assertTrue(self.check(self.text.replace(
            "NOT Gazebo-measured", "Gazebo-measured")))
        self.assertTrue(self.check(self.text.replace(
            "All measured metrics | PD (ki=0) | any seed | not-measured",
            "All measured metrics | PD (ki=0) | any seed | 6 / 6")))


if __name__ == "__main__":
    unittest.main()
