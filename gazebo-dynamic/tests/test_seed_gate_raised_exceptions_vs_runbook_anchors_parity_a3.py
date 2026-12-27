"""Static parity: seed_gate.py raised/handled exceptions vs RUNBOOK.md anchors. AST/text only."""
import ast, collections, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = (ROOT / "scripts/seed_gate.py").read_text(encoding="utf-8")
DOC = (ROOT / "RUNBOOK.md").read_text(encoding="utf-8")
TREE = ast.parse(SRC)

def raised():
    out = []
    for n in ast.walk(TREE):
        if isinstance(n, ast.Raise):
            e = n.exc
            name = e.func.id if isinstance(e, ast.Call) and isinstance(e.func, ast.Name) else ast.unparse(e)
            out.append((name, n.cause is not None))
    return out

def handlers():
    return [ast.unparse(n.type) if n.type else "<bare>"
            for n in ast.walk(TREE) if isinstance(n, ast.ExceptHandler)]

class TestSeedGateExceptions(unittest.TestCase):
    def test_raised_counts_exact(self):
        self.assertEqual(collections.Counter(n for n, _ in raised()),
                         collections.Counter({"DataError": 18, "SystemExit": 1}))
        self.assertEqual(sum(1 for _, chained in raised() if chained), 2)
        self.assertEqual([n for n in ast.walk(TREE) if isinstance(n, ast.Assert)], [])

    def test_custom_exception_class(self):
        classes = {n.name: [ast.unparse(b) for b in n.bases]
                   for n in ast.walk(TREE) if isinstance(n, ast.ClassDef)}
        self.assertEqual(classes.get("DataError"), ["Exception"])

    def test_handlers_exact(self):
        self.assertEqual(handlers(), [
            "(OSError, UnicodeDecodeError, json.JSONDecodeError)",
            "(TypeError, ValueError)",
            "(OSError, UnicodeDecodeError, csv.Error)",
            "DataError", "ValueError", "DataError"])

    def test_doc_exception_tokens_divergence(self):
        # RUNBOOK.md names only ModuleNotFoundError; the raised names
        # (DataError/SystemExit) have no doc anchor, and seed_gate itself
        # is unnamed in RUNBOOK.md -- pinned divergence, not parity.
        toks = sorted(set(re.findall(r"\b[A-Z][A-Za-z]*(?:Error|Exception|Exit|Interrupt)\b", DOC)))
        self.assertEqual(toks, ["ModuleNotFoundError"])
        self.assertNotIn("DataError", DOC)
        self.assertNotIn("seed_gate", DOC)

    def test_cap_and_seed_anchors(self):
        self.assertIn("DEFAULT_CAP = 1.40", SRC)
        self.assertIn("DEFAULT_SEEDS = (7, 42)", SRC)
        self.assertIn("1.40", DOC)
        self.assertIn("6/6", DOC)

if __name__ == "__main__":
    unittest.main()
