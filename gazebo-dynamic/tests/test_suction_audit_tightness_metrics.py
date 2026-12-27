"""suction_audit.py metric names vs SUCTION_TIGHTNESS.md (#1265).

Pin only. Static AST/text, target never imported/executed.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "suction_audit.py"
DOC = GD / "SUCTION_TIGHTNESS.md"


def constants():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    consts = {}
    for n in tree.body:
        if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name):
            try:
                consts[n.targets[0].id] = ast.literal_eval(n.value)
            except (ValueError, SyntaxError):
                pass
    return consts


class SuctionAuditMetrics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.consts = constants()
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.flat = re.sub(r"\s+", " ", DOC.read_text(encoding="utf-8"))

    def test_metric_names_and_constants(self):
        self.assertEqual(self.consts["DEFAULT_ENGAGE_M"], 0.028)
        self.assertEqual(self.consts["SERR_COLUMNS"],
                         ("serr", "suction_err", "suction_error"))
        for name in ("serr_mean_m", "serr_max_m", "time_to_engage_s",
                     "below_engage_samples",
                     "spring_proxy_peak_percent_of_cap",
                     "spring_proxy_near_cap_samples"):
            self.assertIn(name, self.script)

    def test_doc_audit_anchors(self):
        self.assertIn("serr<28mm", self.flat.replace(" ", ""))
        self.assertIn("180·err−10·vel", self.flat.replace(" ", ""))
        self.assertIn("8N", self.flat.replace(" ", ""))

    def test_stale_comment_divergence(self):
        # Divergence pinned in script docstring: one stale plugin
        # comment says 18 N, code/doc cap is 8 N.
        self.assertIn('capped at 18 N', self.script)
        self.assertIn("code caps at 8.0 N", self.script)


if __name__ == "__main__":
    unittest.main()
