"""Static contract: pid_pd/pid_vs_pd.json schema/gains (#560)."""
import json
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FILE = ROOT / "gazebo-dynamic" / "results" / "pid_pd" / "pid_vs_pd.json"
METRICS = {"samples", "error_rms_rad", "error_mean_abs_rad", "error_max_abs_rad",
           "error_final_rad", "torque_rms_nm", "torque_peak_nm",
           "torque_integral_abs_nm_s", "saturation_percent",
           "settling_time_s", "overshoot_percent"}


def check(text):
    errors = []
    try:
        data = json.loads(text)
    except json.JSONDecodeError as exc:
        return [f"JSON: {exc}"]
    if set(data) != {"note", "pid", "pd"}:
        errors.append(f"top-level keys {sorted(data)}")
    note = data.get("note", "")
    for anchor in ["ANALYTIC", "step 0.2 rad", "disturbance 0.1",
                   "kp=8.0", "kd=0.55", "cap=1.4", "not Gazebo-measured"]:
        if anchor not in note:
            errors.append(f"note anchor {anchor!r} missing")
    for layer in ["pid", "pd"]:
        metrics = data.get(layer, {})
        if set(metrics) != METRICS:
            errors.append(f"{layer} metric keys {sorted(metrics)}")
        for key, value in metrics.items():
            if value is None:
                if key != "settling_time_s":
                    errors.append(f"{layer}.{key} null")
            elif not isinstance(value, (int, float)) or not math.isfinite(value):
                errors.append(f"{layer}.{key} not finite numeric")
        if metrics.get("samples") != 3001:
            errors.append(f"{layer} samples != 3001")
        if metrics.get("torque_peak_nm") != 1.4:
            errors.append(f"{layer} torque peak != cap 1.4")
    if data.get("pid", {}).get("error_final_rad", 0) >= \
            data.get("pd", {}).get("error_final_rad", 0):
        errors.append("analytic PID final error not below PD")
    return errors


class TestPidVsPdJsonContract(unittest.TestCase):
    def setUp(self):
        self.text = FILE.read_text()

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.text.replace("kp=8.0", "kp=8.1")))
        self.assertTrue(check(self.text.replace("not Gazebo-measured",
                                                "Gazebo-measured")))


if __name__ == "__main__":
    unittest.main()
