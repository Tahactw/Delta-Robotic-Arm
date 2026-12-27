"""suction_seal.py constants vs SUCTION_TIGHTNESS.md parity (#1019).

Pin only: AST/text, target never imported/executed.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "suction_seal.py"
DOC = GD / "SUCTION_TIGHTNESS.md"


def constants_and_defaults():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    consts, defaults = {}, {}
    for n in tree.body:
        if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name):
            try:
                consts[n.targets[0].id] = ast.literal_eval(n.value)
            except (ValueError, SyntaxError):
                pass
        if isinstance(n, ast.FunctionDef) \
                and n.name == "simulate_lateral":
            args = [a.arg for a in n.args.args]
            for name, dflt in zip(args[-len(n.args.defaults):],
                                  n.args.defaults):
                try:
                    defaults[name] = ast.literal_eval(dflt)
                except (ValueError, SyntaxError):
                    defaults[name] = ast.unparse(dflt)
    return consts, defaults


class SuctionSealDocParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.consts, cls.defaults = constants_and_defaults()
        cls.flat = re.sub(r"\s+", " ", DOC.read_text(encoding="utf-8"))

    def test_constants_exact(self):
        self.assertEqual(self.consts["K_N_PER_M"], 180.0)
        self.assertEqual(self.consts["C_N_S_PER_M"], 10.0)
        self.assertEqual(self.consts["CAP_N"], 8.0)
        self.assertEqual(self.consts["MASS_KG"], 0.05)
        self.assertEqual(self.defaults["distance"], 0.30)
        self.assertEqual(self.defaults["duration"], 1.2)
        self.assertEqual(self.defaults["settle"], 0.6)

    def test_doc_anchors_agree(self):
        self.assertIn("F = 180·err + 10·(v_cup − v_cube)", self.flat)
        self.assertIn("سقف 8 N", self.flat)
        self.assertIn("نقل 0.30 م smoothstep في 1.2 ث", self.flat)
        self.assertIn("قبل متوسط تأخر 9.10 مم / p95 ‏20.20 مم / "
                      "أقصى 20.31 مم", self.flat)
        self.assertIn("بعد متوسط 0.19 مم / p95 ‏0.41 مم / "
                      "أقصى 0.41 مم", self.flat)

    def test_defect_divergence_pinned(self):
        self.assertIn("k=900/c=30", self.flat)
        self.assertIn("180/10", self.flat)


if __name__ == "__main__":
    unittest.main()
