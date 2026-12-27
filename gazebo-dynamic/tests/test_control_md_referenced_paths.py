"""CONTROL.md referenced paths existence parity (#1199)."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
REFERENCED = {'scripts/control.py', 'results/control_log_seed7.csv', 'pickplace/', 'results/control_log.csv', 'scripts/pid_pd_metrics.py', 'gazebo-dynamic/', 'plugin/DeltaControl.cc', '/delta/phase', 'results/run_result.json', 'results/pid_pd/', 'scripts/main.py'}
EXISTING_GD = {'scripts/control.py', 'results/control_log_seed7.csv', 'results/control_log.csv', 'scripts/pid_pd_metrics.py', 'plugin/DeltaControl.cc', 'results/run_result.json', 'results/pid_pd/', 'scripts/main.py'}


def referenced(text):
    return {t.strip() for t in re.findall(r"`([^`]+)`", text)
            if "/" in t and " " not in t and "\n" not in t
            and ":" not in t and "*" not in t}


def errors(text, exists_gd):
    errs = []
    if referenced(text) != REFERENCED:
        errs.append(f"referenced paths drifted: {sorted(referenced(text))}")
    for rel in EXISTING_GD:
        if not exists_gd(rel):
            errs.append(f"referenced path missing: gazebo-dynamic/{rel}")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.text = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.text, lambda p: (GD / p).exists()), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.text.replace("scripts/control.py", "scripts/control2.py"),
                               lambda p: (GD / p).exists()))


if __name__ == "__main__":
    unittest.main()
