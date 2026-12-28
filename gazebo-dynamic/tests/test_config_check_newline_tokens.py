"""config_check.py newline tokens vs CONTROL.md anchors parity (#3408)."""
import io
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
NEWLINE_TOKENS = [17, 19, 21, 22, 23, 24, 25, 26, 27, 28, 30, 33, 34, 35, 37, 38, 40, 41, 42, 44, 45, 46, 49, 50, 53, 54, 55, 56, 57, 60, 61, 62, 63, 64, 67, 68, 69, 70, 73, 84, 87, 90, 93, 99, 102, 105, 108, 113, 116, 117, 118, 119, 120, 122, 123, 124, 125, 126, 127, 128, 129, 130, 131, 132, 133, 134, 136, 137, 138, 139, 140, 141, 142, 144, 150, 153, 154, 157, 158, 159, 160, 161, 162, 164, 165, 166, 167, 170, 173, 174, 177, 179, 180, 182, 183, 185, 186, 188, 191, 192, 193, 194, 195, 197, 198, 200, 203, 204, 205, 208, 209, 211, 212, 214, 217, 218, 219, 222, 223, 226, 228, 229, 231, 232, 233, 234, 236, 238, 241, 242, 244, 245, 246, 247, 248, 249, 250, 251, 254, 255, 256, 257, 258, 259, 260, 261, 262, 264, 265, 271, 272, 273, 274, 276, 277, 280, 281]


def newline_tokens(script):
    return [tok.start[0]
            for tok in tokenize.generate_tokens(
                io.StringIO(script).readline)
            if tok.type == tokenize.NEWLINE]


def errors(script, doc):
    errs = []
    if newline_tokens(script) != NEWLINE_TOKENS:
        errs.append(f"newline tokens drifted: {newline_tokens(script)}")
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
        self.assertTrue(errors(self.s + "q = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
