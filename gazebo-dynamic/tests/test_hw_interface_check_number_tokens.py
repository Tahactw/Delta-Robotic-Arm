"""hw_interface_check.py number tokens vs HARDWARE_INTERFACE.md anchors parity (#3317)."""
import io
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
NUMBERS = ['1.40', '8.0', '0.55', '1.2', '0.03', '8.0', '0.028', '32', '10', '6', '5', '0', '1', '0', '2', '0', '1']


def numbers(script):
    return [tok.string
            for tok in tokenize.generate_tokens(
                io.StringIO(script).readline)
            if tok.type == tokenize.NUMBER]


def errors(script, doc):
    errs = []
    if numbers(script) != NUMBERS:
        errs.append(f"numbers drifted: {numbers(script)}")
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
        self.assertTrue(errors(self.s + "\nq = 7\n", self.d))


if __name__ == "__main__":
    unittest.main()
