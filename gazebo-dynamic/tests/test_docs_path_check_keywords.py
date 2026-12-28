"""docs_path_check.py keyword tokens vs DOCS_AUDIT.md anchors parity (#3223)."""
import io
import keyword
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
KEYWORDS = ['import', 'from', 'import', 'def', 'for', 'in', 'if', 'not', 'in', 'or', 'in', 'or', 'in', 'or', 'continue', 'if', 'or', 'return', 'def', 'for', 'in', 'if', 'else', 'if', 'continue', 'if', 'not', 'or', 'return', 'def', 'None', 'if', 'is', 'None', 'else', 'for', 'in', 'or', 'for', 'in', 'for', 'in', 'if', 'else', 'return', 'if', 'else', 'if']


def keywords(script):
    return [tok.string
            for tok in tokenize.generate_tokens(
                io.StringIO(script).readline)
            if tok.type == tokenize.NAME and keyword.iskeyword(tok.string)]


def errors(script, doc):
    errs = []
    if keywords(script) != KEYWORDS:
        errs.append(f"keywords drifted: {keywords(script)}")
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
        self.assertTrue(errors(self.s + "\npass\n", self.d))


if __name__ == "__main__":
    unittest.main()
