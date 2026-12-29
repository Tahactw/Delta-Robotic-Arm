"""docs_path_check.py indent tokens vs DOCS_AUDIT.md anchors parity (#3376)."""
import io
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
INDENT_TOKENS = [(13, 4), (15, 8), (21, 4), (24, 8), (27, 12), (30, 4), (35, 8), (36, 12)]


def indent_tokens(script):
    return [(tok.start[0], len(tok.string))
            for tok in tokenize.generate_tokens(
                io.StringIO(script).readline)
            if tok.type == tokenize.INDENT]


def errors(script, doc):
    errs = []
    if indent_tokens(script) != INDENT_TOKENS:
        errs.append(f"indent tokens drifted: {indent_tokens(script)}")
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
