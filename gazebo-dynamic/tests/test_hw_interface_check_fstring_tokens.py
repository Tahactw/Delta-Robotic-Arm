"""hw_interface_check.py fstring tokens vs HARDWARE_INTERFACE.md anchors parity (#3437)."""
import io
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
FSTRING_TOKENS = [(24, 'f"'), (28, 'f"'), (31, 'f"'), (42, 'f"'), (46, 'f"'), (48, 'f"'), (50, 'f"'), (73, 'f"')]


def fstring_tokens(script):
    return [(tok.start[0], tok.string)
            for tok in tokenize.generate_tokens(
                io.StringIO(script).readline)
            if tok.type == tokenize.FSTRING_START]


def errors(script, doc):
    errs = []
    if fstring_tokens(script) != FSTRING_TOKENS:
        errs.append(f"fstring tokens drifted: {fstring_tokens(script)}")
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
        self.assertTrue(errors(self.s + "\nq = f'{1}'\n", self.d))


if __name__ == "__main__":
    unittest.main()
