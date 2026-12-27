"""docs_path_check.py parameter annotations vs DOCS_AUDIT.md anchors parity (#1472)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
PARAM_TYPES = [('extract_paths', [('text', None)]), ('missing_paths', [('doc', None), ('repo_root', None)]), ('main', [('argv', None)])]


def param_types(script):
    return [(n.name, [(a.arg, ast.unparse(a.annotation) if a.annotation else None)
                       for a in n.args.args])
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.FunctionDef)]


def errors(script, doc):
    errs = []
    if param_types(script) != PARAM_TYPES:
        errs.append(f"parameter annotations drifted: {param_types(script)}")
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
        self.assertTrue(errors(self.s + "\ndef extra(x: int):\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
