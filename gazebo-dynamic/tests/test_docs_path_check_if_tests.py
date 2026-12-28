"""docs_path_check.py if statements vs DOCS_AUDIT.md anchors parity (#2503)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IF_TESTS = ["__name__ == '__main__'", "'/' not in tok or '=' in tok or '$' in tok or tok.startswith(('http', '/', '-'))", "EXT.search(tok) or tok.endswith('/')", 'GENERATED.search(clean)', 'not ((repo_root / clean).exists() or (doc.parent / clean).exists())']


def if_tests(script):
    return [ast.unparse(n.test)
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.If)]


def errors(script, doc):
    errs = []
    if if_tests(script) != IF_TESTS:
        errs.append(f"if tests drifted: {if_tests(script)}")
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
        self.assertTrue(errors(self.s + "\nif q:\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
