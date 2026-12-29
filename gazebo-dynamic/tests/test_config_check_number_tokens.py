"""config_check.py number tokens vs CONTROL.md anchors parity (#3318)."""
import io
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
NUMBERS = ['1e-9', '1', '1', '0', '1', '1', '1', '1', '1', '1000.0', '1', '2', '1', '2', '1', '2', '0', '1', '0', '2', '0', '0', '2', '1', '0']


def numbers(script):
    return [tok.string
            for tok in tokenize.generate_tokens(
                io.StringIO(script).readline)
            if tok.type == tokenize.NUMBER]


def errors(script, doc):
    errs = []
    if numbers(script) != NUMBERS:
        errs.append(f"numbers drifted: {numbers(script)}")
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
        self.assertTrue(errors(self.s + "\nq = 7\n", self.d))


if __name__ == "__main__":
    unittest.main()
