"""docs_path_check.py string literals vs DOCS_AUDIT.md anchors parity (#3013)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
STRING_COUNT = 24
STRING_SHA256 = "cea37429bfc57ffb8bef0367f5b7d200f7f905cf368a26158bcf10c4dc8d42ae"


def strings(script):
    return [n.value for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Constant) and isinstance(n.value, str)]


def errors(script, doc):
    errs = []
    vals = strings(script)
    if len(vals) != STRING_COUNT:
        errs.append(f"string count drifted: {len(vals)}")
    if hashlib.sha256(json.dumps(vals).encode()).hexdigest() != STRING_SHA256:
        errs.append("string list drifted; update pin deliberately")
    if "docs_path_check" in doc:
        errs.append("DOCS_AUDIT.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/docs_path_check.py").read_text()
        self.d = (GD / "DOCS_AUDIT.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nq = 'x'\n", self.d))


if __name__ == "__main__":
    unittest.main()
