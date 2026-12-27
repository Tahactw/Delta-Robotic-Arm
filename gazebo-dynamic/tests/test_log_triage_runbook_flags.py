"""log_triage.py argparse flags vs RUNBOOK.md flag anchors (#1292).

Static only: AST/text, target never imported/executed.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "log_triage.py"
RUNBOOK = GD / "RUNBOOK.md"
FLAGS = {"--seeds", "--torque-cap", "--closure-warn-mm",
         "--closure-fail-mm", "--burst-rows", "--max-saturation-pct",
         "--stale-gap-factor", "--json", "--self-test"}


def flags_of(text):
    return set(re.findall(r'add_argument\("(--[a-z][a-z-]*)"', text))


class LogTriageFlags(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.runbook = RUNBOOK.read_text(encoding="utf-8")

    def test_flag_set_exact(self):
        self.assertEqual(flags_of(self.script), FLAGS)
        self.assertIn('add_argument("results_dir"', self.script)

    def test_runbook_flag_anchors(self):
        runbook_flags = set(re.findall(r"--[a-z][a-z-]*", self.runbook))
        self.assertEqual(runbook_flags,
                         {"--seed", "--cubes", "--belt", "--exists"})

    def test_no_overlap_divergence(self):
        # Divergence: RUNBOOK flags belong to gen_world/main,
        # none of log_triage's flags appear there.
        for flag in FLAGS:
            self.assertNotIn(flag, self.runbook)


if __name__ == "__main__":
    unittest.main()
