"""forearm_spin_audit.py metric names vs FOREARM_SPIN_AUDIT.md (#1235).

Pin only. Static AST/text, target never imported/executed.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "forearm_spin_audit.py"
DOC = GD / "FOREARM_SPIN_AUDIT.md"


class ForearmSpinAuditMetrics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.flat = re.sub(r"\s+", " ", DOC.read_text(encoding="utf-8"))

    def test_metric_names_in_script(self):
        for name in ("elbow_joint_type", "closure_mm", "verified",
                     "cubes", "seed_evidence", "plugin_notes",
                     "problems", "rods"):
            self.assertIn(name, self.script)
        self.assertIn('seeds: Sequence[int] = (7, 42)', self.script)
        self.assertIn('"delta_robot"', self.script)
        self.assertIn('!= "ball"', self.script)

    def test_doc_metric_anchors(self):
        self.assertIn("| tau_fit med |", self.flat)
        self.assertIn("episodes ≤0.13 s above 1 rad/s", self.flat)
        self.assertIn("residual RMS ≤0.38 rad/s", self.flat)
        self.assertIn("closure mean 0.351/0.356 mm", self.flat)

    def test_metric_divergence(self):
        # Divergence: tau_fit/residual are spin_decay metrics,
        # not computed by forearm_spin_audit.py.
        self.assertNotIn("tau_fit", self.script)
        self.assertNotIn("residual", self.script)


if __name__ == "__main__":
    unittest.main()
