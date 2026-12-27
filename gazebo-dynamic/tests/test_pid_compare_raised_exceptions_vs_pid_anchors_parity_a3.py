"""Static parity: pid_compare.py raised/handled exceptions vs PID.md anchors. AST/text only.

Bench layer is analytic, not measured; PD seed 42 is not claimed.
"""
import ast, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = (ROOT / "scripts/pid_compare.py").read_text(encoding="utf-8")
DOC = (ROOT / "PID.md").read_text(encoding="utf-8")
TREE = ast.parse(SRC)

class TestPidCompareExceptions(unittest.TestCase):
    def test_raised_set_empty(self):
        self.assertEqual([n for n in ast.walk(TREE) if isinstance(n, ast.Raise)], [])
        self.assertEqual([n for n in ast.walk(TREE) if isinstance(n, ast.Assert)], [])

    def test_no_handlers_or_custom_exception(self):
        self.assertEqual([n for n in ast.walk(TREE) if isinstance(n, ast.ExceptHandler)], [])
        self.assertEqual([n for n in ast.walk(TREE) if isinstance(n, ast.Try)], [])
        self.assertEqual([n.name for n in ast.walk(TREE) if isinstance(n, ast.ClassDef)], [])

    def test_doc_exception_tokens_empty_parity(self):
        # Empty/empty parity: neither side names an exception type.
        toks = sorted(set(re.findall(r"\b[A-Z][A-Za-z]*(?:Error|Exception|Exit|Interrupt)\b", DOC)))
        self.assertEqual(toks, [])

    def test_gain_and_clamp_anchors(self):
        self.assertIn("KP, KD, KI_PID = 8.0, 0.55, 1.2", SRC)
        self.assertIn("INTEGRAL_CLAMP = 0.03", SRC)
        self.assertIn("kp=8, kd=0.55, ki=1.2", DOC)
        self.assertIn("integral clamp \u00b10.03", DOC)
        self.assertIn("0.036", DOC)  # clamp x ki authority cap

    def test_cap_anchor_and_pd_seed42_not_claimed(self):
        self.assertIn("TORQUE_CAP_NM", SRC)
        self.assertIn("hard cap 1.40", DOC)
        self.assertIn("PD seed 42", DOC)
        self.assertIn("not claimed", DOC)

if __name__ == "__main__":
    unittest.main()
