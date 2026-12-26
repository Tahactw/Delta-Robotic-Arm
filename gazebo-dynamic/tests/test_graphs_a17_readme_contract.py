"""Static contract for octave-pid-b/graphs-A17/README-A17.md (#385).

Read-only: checks README text, PNG signatures/sizes, and bench CSV only.
No Octave execution, no Gazebo/simulation.
"""
import csv
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GRAPHS = ROOT / "octave-pid-b" / "graphs-A17"
README = GRAPHS / "README-A17.md"
CSV = ROOT / "gazebo-dynamic" / "results" / "pid_compare.csv"
PNG_MAGIC = b"\x89PNG\r\n\x1a\n"
PNG_SIZES = {
    "bench_01_overshoot_pct.png": 12377,
    "bench_02_settling_time_s.png": 13758,
    "bench_03_steady-state_error_mrad.png": 16585,
    "bench_04_rms_error_mrad.png": 13064,
    "bench_05_rms_torque_nm.png": 14979,
}
CASES = ["PD_payload0.0", "PD_payload0.05",
         "PID_payload0.0", "PID_payload0.05"]
LITERALS = [
    "gazebo-dynamic/results/pid_compare.csv",
    "PD (ki=0) vs PID (ki=1.2)",
    "kp=8, kd=0.55, cap 1.40",
    "payload 0 / 0.05 kg",
    '"not Gazebo-measured" (context only',
    "No PD-vs-PID Gazebo time series exists",
    "are **not measured** and are not plotted",
    "octave --no-gui octave-pid-b/graphs-A17/make_graphs_A17.m",
    "done: summary metrics only; time response NOT MEASURED",
]


def errors(text, png_info, cases):
    errs = []
    for name, size in PNG_SIZES.items():
        if f"`{name}`" not in text:
            errs.append(f"PNG not named in README: {name}")
        info = png_info.get(name)
        if info is None:
            errs.append(f"PNG missing: {name}")
        else:
            actual_size, magic_ok = info
            if actual_size != size:
                errs.append(f"PNG size drift {name}: {actual_size} != {size}")
            if not magic_ok:
                errs.append(f"PNG signature missing: {name}")
    if cases != CASES:
        errs.append(f"bench cases drift: {cases}")
    for lit in LITERALS:
        if lit not in text:
            errs.append(f"literal missing: {lit}")
    return errs


class GraphsA17ReadmeContract(unittest.TestCase):
    def setUp(self):
        self.text = README.read_text()
        self.png_info = {}
        for name in PNG_SIZES:
            path = GRAPHS / name
            if path.exists():
                self.png_info[name] = (
                    path.stat().st_size,
                    path.read_bytes()[:8] == PNG_MAGIC)
        with CSV.open(newline="") as fh:
            self.cases = [row["case"] for row in csv.DictReader(fh)]

    def check(self, text=None, png_info=None, cases=None):
        return errors(self.text if text is None else text,
                      self.png_info if png_info is None else png_info,
                      self.cases if cases is None else cases)

    def test_contract(self):
        self.assertEqual(self.check(), [])

    def test_mutations_fail(self):
        self.assertTrue(self.check(text=self.text.replace(
            "time response NOT MEASURED", "time response measured")))
        self.assertTrue(self.check(text=self.text.replace(
            "bench_01_overshoot_pct.png", "bench_01_overshoot.png")))
        bad = dict(self.png_info)
        bad["bench_01_overshoot_pct.png"] = (999, True)
        self.assertTrue(self.check(png_info=bad))
        self.assertTrue(self.check(cases=self.cases[:3]))


if __name__ == "__main__":
    unittest.main()
