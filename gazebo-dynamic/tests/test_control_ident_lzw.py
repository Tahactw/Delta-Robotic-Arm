"""control.py identifier lzw vs CONTROL.md anchors parity (#6856)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_LZW = [773, 0.802699896158, 955]
CHAR_LZW = [1899, 0.370031176929, 1944]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def lzw(vals):
    dictionary = {(x,) for x in set(vals)}
    w = ()
    codes = 0
    for x in vals:
        wx = w + (x,)
        if wx in dictionary:
            w = wx
        else:
            codes += 1
            dictionary.add(wx)
            w = (x,)
    if w:
        codes += 1
    return [codes, round(codes / len(vals), 12), len(dictionary)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if lzw(vals) != IDENT_LZW:
        errs.append("identifier lzw profile drifted; update pin deliberately")
    if lzw(list("".join(vals))) != CHAR_LZW:
        errs.append("identifier character lzw profile drifted; update pin")
    if "control" not in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/control.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nzzlzw = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
