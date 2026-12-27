"""suction_tightness.py constants vs SUCTION_TIGHTNESS.md anchors (#1130).

Pin only, distinct from #987: recomputes the doc table's spring-proxy
anchors from the script constants. AST/text, target never executed.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "suction_tightness.py"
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


class SuctionAnchorRecompute(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.consts = constants()
        cls.flat = re.sub(r"\s+", " ", DOC.read_text(encoding="utf-8"))

    def test_spring_proxy_anchors_recompute(self):
        k = self.consts["SPRING_K"]
        self.assertEqual(k, 180.0)
        # Doc table: max serr 37.5 mm (seed7) / 35.8 mm (seed42),
        # spring proxy 6.76 N / 6.45 N.
        self.assertIn("37.5 مم (حلقة 0)", self.flat)
        self.assertIn("35.8 مم (حلقة 0)", self.flat)
        self.assertAlmostEqual(k * 0.0375, 6.76, delta=0.02)  # doc rounds serr
        self.assertAlmostEqual(k * 0.0358, 6.45, delta=0.02)
        self.assertIn("6.76 N", self.flat)
        self.assertIn("6.45 N", self.flat)

    def test_engage_and_cap_anchors(self):
        self.assertEqual(self.consts["ENGAGE_MM"], 28.0)
        self.assertEqual(self.consts["CAP_N"], 8.0)
        self.assertIn("عينات >28 مم بعد الانخراط", self.flat)
        self.assertIn("13 (كلها حلقة 0)", self.flat)
        self.assertIn("17 (كلها حلقة 0)", self.flat)
        # Proxy peaks stay under the 8 N cap.
        self.assertLess(180.0 * 0.0375, self.consts["CAP_N"])

    def test_weight_anchor_recompute(self):
        self.assertAlmostEqual(0.05 * 9.81, 0.49, places=2)
        self.assertIn("وزن المكعب 0.49 N مقابل سقف 8 N (≈16×)",
                      self.flat)
        self.assertAlmostEqual(8.0 / (0.05 * 9.81), 16.3, places=1)


if __name__ == "__main__":
    unittest.main()
