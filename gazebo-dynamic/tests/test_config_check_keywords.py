"""config_check.py keyword tokens vs CONTROL.md anchors parity (#3225)."""
import io
import keyword
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
KEYWORDS = ['from', 'import', 'import', 'import', 'import', 'import', 'import', 'import', 'as', 'from', 'import', 'from', 'import', 'class', 'def', 'None', 'def', 'return', 'for', 'in', 'if', 'def', 'return', 'for', 'in', 'if', 'class', 'def', 'try', 'return', 'except', 'as', 'raise', 'from', 'def', 'if', 'is', 'None', 'raise', 'return', 'def', 'return', 'def', 'return', 'def', 'return', 'def', 'try', 'except', 'as', 'raise', 'from', 'def', 'for', 'in', 'if', 'is', 'None', 'raise', 'try', 'except', 'as', 'raise', 'from', 'if', 'not', 'raise', 'return', 'None', 'None', 'for', 'in', 'if', 'in', 'or', 'if', 'is', 'not', 'None', 'and', 'is', 'not', 'None', 'return', 'def', 'return', 'def', 'None', 'or', 'or', 'or', 'or', 'if', 'and', 'else', 'if', 'is', 'None', 'elif', 'else', 'if', 'not', 'elif', 'for', 'in', 'else', 'if', 'not', 'elif', 'for', 'in', 'else', 'if', 'and', 'in', 'and', 'else', 'if', 'not', 'elif', 'for', 'in', 'else', 'return', 'def', 'None', 'None', 'None', 'None', 'None', 'None', 'try', 'except', 'as', 'if', 'else', 'return', 'or', 'and', 'if', 'if', 'else', 'False', 'else', 'for', 'in', 'if', 'else', 'return', 'if', 'else', 'if']


def keywords(script):
    return [tok.string
            for tok in tokenize.generate_tokens(
                io.StringIO(script).readline)
            if tok.type == tokenize.NAME and keyword.iskeyword(tok.string)]


def errors(script, doc):
    errs = []
    if keywords(script) != KEYWORDS:
        errs.append(f"keywords drifted: {keywords(script)}")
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
        self.assertTrue(errors(self.s + "\npass\n", self.d))


if __name__ == "__main__":
    unittest.main()
