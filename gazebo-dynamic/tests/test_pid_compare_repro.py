"""Reproducibility check for results/pid_compare.{json,csv} (#164).

Layer 1 of PID.md is a deterministic analytic step bench (single
joint, instant step, no Gazebo): scripts/pid_compare.py run_step()
must regenerate the committed bench_step + ki_sweep numbers exactly
(documented tuning kp=8, kd=0.55, PID ki=1.2 vs PD ki=0, cap
1.40 N*m, payload 0 / 50 g). Layer 2 Gazebo seed-gate numbers in
PID.md are measured (Dash gate) and are NOT regenerated here; the
committed json "gazebo" section stays empty and PD seed 42 remains
interrupted/not claimed.

Run: python3 -m unittest discover -s gazebo-dynamic/tests -v
"""
import csv
import json
import os
import sys
import unittest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
import pid_compare as pc  # noqa: E402

RESULTS = os.path.join(HERE, "..", "results")
METRICS = ("overshoot_pct", "settling_s", "ss_error_mrad",
           "rms_error_mrad", "peak_torque_nm", "rms_torque_nm",
           "saturation_pct")


class TestPidCompareRepro(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(os.path.join(RESULTS, "pid_compare.json")) as f:
            cls.committed = json.load(f)

    def test_documented_tuning(self):
        self.assertEqual(self.committed["gains"],
                         {"kp": 8.0, "kd": 0.55, "ki_pid": 1.2,
                          "ki_pd": 0.0, "cap_nm": 1.4})
        self.assertEqual((pc.KP, pc.KD, pc.KI_PID), (8.0, 0.55, 1.2))

    def test_bench_step_regenerates_exactly(self):
        for name, ki in (("PD", 0.0), ("PID", pc.KI_PID)):
            for payload in (0.0, 0.05):
                key = f"{name}_payload{payload}"
                regen, _ = pc.run_step(ki, payload)
                want = self.committed["bench_step"][key]
                self.assertEqual(regen["ki"], want["ki"], key)
                self.assertEqual(regen["payload_kg"],
                                 want["payload_kg"], key)
                for m in METRICS:
                    self.assertAlmostEqual(regen[m], want[m],
                                           places=12,
                                           msg=f"{key} {m}")

    def test_ki_sweep_regenerates_exactly(self):
        sweep = [pc.run_step(ki, 0.05)[0]
                 for ki in (0.0, 0.3, 0.6, 1.2, 2.4, 4.8)]
        self.assertEqual(len(sweep),
                         len(self.committed["ki_sweep_payload"]))
        for regen, want in zip(sweep,
                               self.committed["ki_sweep_payload"]):
            self.assertEqual(regen["ki"], want["ki"])
            for m in METRICS:
                self.assertAlmostEqual(regen[m], want[m], places=12,
                                       msg=f"ki={want['ki']} {m}")

    def test_csv_matches_json_bench(self):
        with open(os.path.join(RESULTS, "pid_compare.csv"),
                  newline="") as f:
            rows = {r["case"]: r for r in csv.DictReader(f)}
        self.assertEqual(set(rows),
                         set(self.committed["bench_step"]))
        for key, want in self.committed["bench_step"].items():
            for m in METRICS:
                self.assertEqual(rows[key][m], f"{want[m]:.4f}",
                                 f"{key} {m}")

    def test_gazebo_layer_not_fabricated(self):
        # Measured Layer 2 lives in PID.md (Dash gate); the bench
        # script must not invent Gazebo numbers into the json.
        self.assertEqual(self.committed["gazebo"], {})


if __name__ == "__main__":
    unittest.main()
