"""SUCTION_TIGHTNESS.md vs suction_tightness.py constants parity (#987).

Pin only: AST/text, target never imported/executed, no source edits.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
DOC = GD / "SUCTION_TIGHTNESS.md"
SCRIPT = GD / "scripts" / "suction_tightness.py"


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


class SuctionTightnessParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.consts = constants()
        cls.doc = DOC.read_text(encoding="utf-8")
        cls.flat = re.sub(r"\s+", " ", cls.doc)

    def test_constants_exact(self):
        self.assertEqual(self.consts["ENGAGE_MM"], 28.0)
        self.assertEqual(self.consts["SPRING_K"], 180.0)
        self.assertEqual(self.consts["CAP_N"], 8.0)

    def test_doc_anchors_agree(self):
        self.assertIn("serr < 28 mm", self.flat)
        self.assertIn("180·err − 10·vel", self.flat)
        self.assertIn("بسقف 8 N", self.flat)
        self.assertIn("وزن المكعب 0.49 N مقابل سقف 8 N", self.flat)
        # 0.05 kg * 9.81 = 0.4905 N, the doc's rounded 0.49 N.
        self.assertAlmostEqual(0.05 * 9.81, 0.49, places=2)

    def test_defect_divergence_pinned_both_sides(self):
        # Both sides pin target law 180/10 and flag merged k900/c30.
        script = SCRIPT.read_text(encoding="utf-8")
        self.assertIn("DEFECT #120", script)
        self.assertIn("k=900/c=30", self.flat)
        self.assertIn("180/10", self.flat)
        self.assertIn("sorted = verified = 6/6", self.flat)


if __name__ == "__main__":
    unittest.main()
