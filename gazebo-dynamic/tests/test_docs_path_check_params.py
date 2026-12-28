"""docs_path_check.py function parameters vs DOCS_AUDIT.md anchors parity (#1346)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
PARAMS = [('extract_paths', ['text']), ('missing_paths', ['doc', 'repo_root']), ('main', ['argv'])]


def params(script):
    return [(n.name, [a.arg for a in n.args.args])
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.FunctionDef)]


def errors(script, doc):
    errs = []
    if params(script) != PARAMS:
        errs.append(f"function parameters drifted: {params(script)}")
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
        self.assertTrue(errors(self.s.replace("def main(argv", "def main(args"), self.d))


if __name__ == "__main__":
    unittest.main()
