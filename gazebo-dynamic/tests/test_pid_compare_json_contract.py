"""Static contract: results/pid_compare.json schema/gains (#606)."""
import json
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FILE = ROOT / "gazebo-dynamic" / "results" / "pid_compare.json"
METRICS = {"ki", "payload_kg", "overshoot_pct", "settling_s",
           "ss_error_mrad", "rms_error_mrad", "peak_torque_nm",
           "rms_torque_nm", "saturation_pct"}
BENCH = {"PD_payload0.0": (0.0, 0.0), "PD_payload0.05": (0.0, 0.05),
         "PID_payload0.0": (1.2, 0.0), "PID_payload0.05": (1.2, 0.05)}
SWEEP_KI = [0.0, 0.3, 0.6, 1.2, 2.4, 4.8]


def check_entry(errors, label, entry, ki, payload):
    if set(entry) != METRICS:
        errors.append(f"{label} metric keys {sorted(entry)}")
    for key, value in entry.items():
        if not isinstance(value, (int, float)) or not math.isfinite(value):
            errors.append(f"{label}.{key} not finite numeric")
    if entry.get("ki") != ki or entry.get("payload_kg") != payload:
        errors.append(f"{label} ki/payload labelling")
    if entry.get("peak_torque_nm") != 1.4:
        errors.append(f"{label} peak torque != cap 1.4")


def check(text):
    errors = []
    try:
        data = json.loads(text)
    except json.JSONDecodeError as exc:
        return [f"JSON: {exc}"]
    if set(data) != {"gains", "bench_step", "ki_sweep_payload", "gazebo"}:
        errors.append(f"top-level keys {sorted(data)}")
    if data.get("gains") != {"kp": 8.0, "kd": 0.55, "ki_pid": 1.2,
                             "ki_pd": 0.0, "cap_nm": 1.4}:
        errors.append(f"gains {data.get('gains')}")
    bench = data.get("bench_step", {})
    if set(bench) != set(BENCH):
        errors.append(f"bench_step keys {sorted(bench)}")
    for label, (ki, payload) in BENCH.items():
        if label in bench:
            check_entry(errors, label, bench[label], ki, payload)
    sweep = data.get("ki_sweep_payload", [])
    if [e.get("ki") for e in sweep] != SWEEP_KI:
        errors.append(f"sweep ki {[e.get('ki') for e in sweep]}")
    for entry in sweep:
        check_entry(errors, f"sweep ki={entry.get('ki')}", entry,
                    entry.get("ki"), 0.05)
    # Layer labelling: no Gazebo-measured layer is claimed here.
    if data.get("gazebo") != {}:
        errors.append("gazebo layer not empty; labelling changed")
    return errors


class TestPidCompareJsonContract(unittest.TestCase):
    def setUp(self):
        self.text = FILE.read_text()

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.text.replace('"kp": 8.0', '"kp": 8.1')))
        self.assertTrue(check(self.text.replace('"ki_pd": 0.0',
                                                '"ki_pd": 1.2')))
        self.assertTrue(check(self.text.replace('"gazebo": {}',
                                                '"gazebo": {"x": 1}')))


if __name__ == "__main__":
    unittest.main()
