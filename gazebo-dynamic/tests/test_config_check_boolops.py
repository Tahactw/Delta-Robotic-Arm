"""config_check.py bool ops vs CONTROL.md anchors parity (#1932)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
BOOLOPS = [('Or', ['overrides', "root / 'run.sh'"]), ('Or', ['overrides', "root / 'README.md'"]), ('Or', ['overrides', "root / 'RUNBOOK.md'"]), ('Or', ['overrides', "root / 'worlds' / 'pickplace.sdf'"]), ('And', ['close', 'close']), ('And', ['doc_seeds == book_seeds', 'seed_default in doc_seeds', "book['seed'] == seed_default"]), ('Or', ['report.failures > 0', 'args.strict and report.warnings > 0']), ('And', ['args', 'report.warnings > 0']), ('Or', ['plugin', "''"]), ('And', ['low is not None', 'high is not None'])]


def boolops(script):
    out = []
    for n in ast.walk(ast.parse(script)):
        if isinstance(n, ast.BoolOp):
            roots = []
            for v in n.values:
                x = v
                while isinstance(x, (ast.Attribute, ast.Subscript, ast.Call)):
                    x = x.value if not isinstance(x, ast.Call) else x.func
                roots.append(x.id if isinstance(x, ast.Name) else ast.unparse(v))
            out.append((type(n.op).__name__, roots))
    return out


def errors(script, doc):
    errs = []
    if boolops(script) != BOOLOPS:
        errs.append(f"bool ops drifted: {boolops(script)}")
    if "config_check" in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/config_check.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\n_x = q or r\n", self.d))


if __name__ == "__main__":
    unittest.main()
