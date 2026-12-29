"""config_check.py indent tokens vs CONTROL.md anchors parity (#3378)."""
import io
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
INDENT_TOKENS = [(35, 4), (38, 8), (42, 8), (46, 8), (50, 4), (54, 4), (55, 8), (57, 8), (61, 4), (63, 8), (68, 4), (77, 4), (103, 4), (117, 4), (118, 8), (120, 8), (123, 8), (125, 12), (126, 16), (128, 16), (130, 16), (132, 16), (138, 8), (139, 12), (142, 16), (154, 4), (158, 4), (171, 8), (175, 8), (181, 8), (184, 8), (187, 8), (194, 8), (196, 8), (199, 8), (206, 8), (210, 8), (213, 8), (220, 8), (224, 8), (230, 8), (233, 8), (235, 8), (242, 4), (256, 8), (258, 8), (259, 12), (261, 12), (266, 8), (273, 8), (274, 12), (281, 4)]


def indent_tokens(script):
    return [(tok.start[0], len(tok.string))
            for tok in tokenize.generate_tokens(
                io.StringIO(script).readline)
            if tok.type == tokenize.INDENT]


def errors(script, doc):
    errs = []
    if indent_tokens(script) != INDENT_TOKENS:
        errs.append(f"indent tokens drifted: {indent_tokens(script)}")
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
        self.assertTrue(errors(self.s + "\nif q:\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
