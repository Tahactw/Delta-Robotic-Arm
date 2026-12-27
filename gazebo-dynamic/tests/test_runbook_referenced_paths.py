"""gazebo-dynamic/RUNBOOK.md referenced paths existence (#1170)."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
REFERENCED = {"results/control_log.csv", "results/delta_gazebo.mp4",
              "results/run_result.json", "results/run_result_seed42.json",
              "results/run_result_seed7.json", "scripts/gen_world.py",
              "scripts/main.py", "scripts/metrics_report.py"}


def errors(text, exists):
    errs = []
    found = set(re.findall(r"(?:scripts|results)/[a-z_0-9]+\.(?:py|json|csv|mp4)", text))
    if found != REFERENCED:
        errs.append(f"RUNBOOK referenced paths drifted: {sorted(found)}")
    for rel in REFERENCED - {"results/delta_gazebo.mp4"}:  # generated output, untracked
        if not exists(rel):
            errs.append(f"referenced path missing: gazebo-dynamic/{rel}")
    if "plugin/build.sh" not in text or not exists("plugin/build.sh"):
        errs.append("plugin/build.sh reference/existence drifted")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.text = (GD / "RUNBOOK.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.text, lambda p: (GD / p).exists()), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.text.replace("scripts/main.py", "scripts/main2.py"),
                               lambda p: (GD / p).exists()))


if __name__ == "__main__":
    unittest.main()
