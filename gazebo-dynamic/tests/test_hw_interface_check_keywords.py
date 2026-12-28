"""hw_interface_check.py keyword tokens vs HARDWARE_INTERFACE.md anchors parity (#3224)."""
import io
import keyword
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
KEYWORDS = ['import', 'from', 'import', 'def', 'for', 'in', 'if', 'for', 'in', 'if', 'for', 'in', 'if', 'if', 'not', 'in', 'or', 'not', 'in', 'if', 'or', 'if', 'not', 'in', 'if', 'or', 'for', 'in', 'def', 'if', 'and', 'not', 'elif', 'for', 'in', 'elif', 'for', 'in', 'False', 'if', 'return', 'def', 'if', 'else', 'None', 'assert', 'if', 'is', 'not', 'None', 'assert', 'not', 'return', 'def', 'None', 'if', 'is', 'not', 'None', 'else', 'if', 'in', 'return', 'if', 'else', 'if', 'not', 'return', 'for', 'in', 'if', 'not', 'else', 'return', 'if', 'not', 'else', 'if']


def keywords(script):
    return [tok.string
            for tok in tokenize.generate_tokens(
                io.StringIO(script).readline)
            if tok.type == tokenize.NAME and keyword.iskeyword(tok.string)]


def errors(script, doc):
    errs = []
    if keywords(script) != KEYWORDS:
        errs.append(f"keywords drifted: {keywords(script)}")
    if "hw_interface_check" not in doc:
        errs.append("HARDWARE_INTERFACE.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/hw_interface_check.py").read_text()
        self.d = (GD / "HARDWARE_INTERFACE.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\npass\n", self.d))


if __name__ == "__main__":
    unittest.main()
