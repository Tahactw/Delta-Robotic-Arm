"""hw_interface_check.py indent tokens vs HARDWARE_INTERFACE.md anchors parity (#3377)."""
import io
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
INDENT_TOKENS = [(20, 4), (24, 8), (27, 8), (28, 12), (30, 8), (31, 12), (34, 8), (37, 8), (39, 8), (43, 8), (45, 8), (46, 12), (48, 12), (50, 12), (54, 8), (58, 4), (63, 8), (68, 4), (70, 8), (73, 8), (76, 8), (82, 4)]


def indent_tokens(script):
    return [(tok.start[0], len(tok.string))
            for tok in tokenize.generate_tokens(
                io.StringIO(script).readline)
            if tok.type == tokenize.INDENT]


def errors(script, doc):
    errs = []
    if indent_tokens(script) != INDENT_TOKENS:
        errs.append(f"indent tokens drifted: {indent_tokens(script)}")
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
        self.assertTrue(errors(self.s + "\nif q:\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
