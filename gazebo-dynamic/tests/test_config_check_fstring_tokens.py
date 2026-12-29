"""config_check.py fstring tokens vs CONTROL.md anchors parity (#3438)."""
import io
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
FSTRING_TOKENS = [(57, 'f"'), (63, 'f"'), (120, 'f"'), (126, 'f"'), (130, 'f"'), (132, 'f"'), (172, 'f"'), (173, 'f"'), (176, 'f"'), (177, 'f"'), (185, 'f"'), (188, 'f"'), (197, 'f"'), (200, 'f"'), (207, 'f"'), (211, 'f"'), (214, 'f"'), (221, 'f"'), (225, 'f"'), (226, 'f"'), (233, 'f"'), (236, 'f"'), (261, 'f"'), (274, 'f"'), (275, 'f"'), (276, 'f"')]


def fstring_tokens(script):
    return [(tok.start[0], tok.string)
            for tok in tokenize.generate_tokens(
                io.StringIO(script).readline)
            if tok.type == tokenize.FSTRING_START]


def errors(script, doc):
    errs = []
    if fstring_tokens(script) != FSTRING_TOKENS:
        errs.append(f"fstring tokens drifted: {fstring_tokens(script)}")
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
        self.assertTrue(errors(self.s + "\nq = f'{1}'\n", self.d))


if __name__ == "__main__":
    unittest.main()
