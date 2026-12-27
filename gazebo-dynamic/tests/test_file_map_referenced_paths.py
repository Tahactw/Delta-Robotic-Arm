"""FILE_MAP.md referenced paths existence parity (#1231).

Generated/untracked referenced outputs pinned separately:
plugin/libDeltaControl.so and the two delta_gazebo mp4s.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
EXISTING = {
    "plugin/DeltaControl.cc", "plugin/build.sh", "results/control_log.csv",
    "results/control_log_seed42.csv", "results/control_log_seed7.csv",
    "results/delta_gazebo_seed7.mp4", "results/final_frame.png",
    "results/run_result.json", "results/run_result_seed42.json",
    "results/run_result_seed7.json", "scripts/analyze_results.py",
    "scripts/gen_world.py", "scripts/kinematics.py", "scripts/main.py",
    "scripts/metrics_report.py", "scripts/validate_world.py",
    "tests/test_kinematics.py", "worlds/pickplace.sdf",
}
GENERATED = {"plugin/libDeltaControl.so", "results/delta_gazebo.mp4",
             "results/delta_gazebo_h264.mp4"}


def errors(text, exists):
    errs = []
    for rel in EXISTING | GENERATED:
        if rel not in text:
            errs.append(f"FILE_MAP no longer references {rel}")
    for rel in EXISTING:
        if not exists(rel):
            errs.append(f"referenced path missing: gazebo-dynamic/{rel}")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.text = (GD / "FILE_MAP.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.text, lambda p: (GD / p).exists()), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.text.replace("scripts/main.py", "scripts/main2.py"),
                               lambda p: (GD / p).exists()))


if __name__ == "__main__":
    unittest.main()
