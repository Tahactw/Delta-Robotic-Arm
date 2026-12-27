"""graphs-A17 README vs make_graphs_A17.m parity (#878). Text only."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DIR = ROOT / "octave-pid-b" / "graphs-A17"
BENCH_PNGS = ["bench_01_overshoot_pct.png", "bench_02_settling_time_s.png",
              "bench_03_steady-state_error_mrad.png",
              "bench_04_rms_error_mrad.png", "bench_05_rms_torque_nm.png"]


class GraphsA17Parity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.readme = (DIR / "README-A17.md").read_text(encoding="utf-8")
        cls.script = (DIR / "make_graphs_A17.m").read_text(encoding="utf-8")
        cls.readme_flat = re.sub(r"\s+", " ", cls.readme)
        cls.script_flat = re.sub(r"\s+", " ", cls.script)

    def test_sole_plotted_source_and_gains(self):
        for flat in (self.readme_flat, self.script_flat):
            self.assertIn("gazebo-dynamic/results/pid_compare.csv", flat)
            self.assertIn("ki=0", flat)
            self.assertIn("ki=1.2", flat)
            self.assertIn("kp=8", flat)
            self.assertIn("kd=0.55", flat)
            self.assertIn("cap 1.40", flat)
        self.assertTrue((ROOT / "gazebo-dynamic/results/pid_compare.csv")
                        .exists())

    def test_four_bench_cases_and_labels(self):
        self.assertIn("assert(size(data, 1) == 4, 'expected 4 bench cases')",
                      self.script)
        for label in ("PD 0kg", "PD 0.05kg", "PID 0kg", "PID 0.05kg"):
            self.assertIn(label, self.script)
        for case in ("PD_payload0.0", "PD_payload0.05",
                     "PID_payload0.0", "PID_payload0.05"):
            self.assertIn(case, self.readme_flat)

    def test_output_pattern_pngs_and_pngcairo(self):
        self.assertIn("sprintf('bench_%02d_%s.png'", self.script)
        self.assertIn("-dpngcairo", self.script)
        self.assertIn("pngcairo", self.readme_flat)
        self.assertIn("no Ghostscript", self.readme_flat)
        for name in BENCH_PNGS:
            self.assertIn(name, self.readme)
            self.assertTrue((DIR / name).exists(), name)

    def test_not_measured_labelling(self):
        self.assertIn("No PD-vs-PID Gazebo time series exists",
                      self.readme_flat)
        self.assertIn("not measured", self.readme_flat)
        self.assertIn("time response NOT MEASURED", self.script_flat)


if __name__ == "__main__":
    unittest.main()
