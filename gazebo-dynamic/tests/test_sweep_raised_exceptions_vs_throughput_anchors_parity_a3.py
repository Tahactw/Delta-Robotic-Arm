"""Static parity: sweep.py raised/handled exceptions vs THROUGHPUT.md anchors. AST/text only."""
import ast, collections, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = (ROOT / "scripts/sweep.py").read_text(encoding="utf-8")
DOC = (ROOT / "THROUGHPUT.md").read_text(encoding="utf-8")
TREE = ast.parse(SRC)

def raised():
    out = []
    for n in ast.walk(TREE):
        if isinstance(n, ast.Raise):
            out.append(ast.unparse(n.exc.func) if isinstance(n.exc, ast.Call) else ast.unparse(n.exc))
    return out

def handlers():
    return [ast.unparse(n.type) if n.type else "<bare>"
            for n in ast.walk(TREE) if isinstance(n, ast.ExceptHandler)]

class TestSweepExceptions(unittest.TestCase):
    def test_raised_set_empty(self):
        # sweep.py raises nothing itself; failures are recorded, not raised.
        self.assertEqual(raised(), [])
        self.assertEqual([n for n in ast.walk(TREE) if isinstance(n, ast.Assert)], [])

    def test_handlers_exact(self):
        self.assertEqual(handlers(), ["ValueError", "Exception"])
        self.assertIn('reasons.append(f"scenario_invalid: {exc}")', SRC)
        self.assertIn('row["failures"] = f"{type(exc).__name__}: {exc}"[:300]', SRC)

    def test_doc_exception_tokens_exact(self):
        toks = re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*(?:Error|Exception|Exit|Interrupt)\b", DOC)
        self.assertEqual(collections.Counter(toks), {"ValueError": 1})
        self.assertIn("`kinematics.ik` raises ValueError, `send_q` did not catch", DOC)

    def test_divergence_valueerror_handled_not_raised(self):
        # Doc's only exception anchor is raised by kinematics.ik, not sweep.py;
        # in sweep.py ValueError is only caught (preflight), Exception only caught.
        self.assertNotIn("ValueError", raised())
        self.assertIn("ValueError", handlers())
        self.assertNotIn("Exception", DOC)
        self.assertIn("sys.exit(main())", SRC)  # exit path, not a raise statement

    def test_measured_anchors_unchanged(self):
        # Dash gate record in doc, not re-measured here.
        for a in ("MEASURED-VERIFIED 12/12", "cycle 10.36 s/cube", "saturation 0.79%",
                  "13.0 cubes/min claim are withdrawn"):
            self.assertIn(a, DOC)

if __name__ == "__main__":
    unittest.main()
