"""docs_path_check.py function signatures vs DOCS_AUDIT.md anchors parity (#2863)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SIGNATURES = [('extract_paths', ['text'], None, [], None), ('missing_paths', ['doc', 'repo_root'], None, [], None), ('main', ['argv'], None, [], None)]


def signatures(script):
    out = []
    for n in ast.walk(ast.parse(script)):
        if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)):
            a = n.args
            out.append((n.name,
                        [x.arg for x in a.posonlyargs + a.args],
                        a.vararg.arg if a.vararg else None,
                        [x.arg for x in a.kwonlyargs],
                        a.kwarg.arg if a.kwarg else None))
    return out


def errors(script, doc):
    errs = []
    if signatures(script) != SIGNATURES:
        errs.append(f"signatures drifted: {signatures(script)}")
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
        self.assertTrue(errors(self.s + "\ndef _q(x):\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
