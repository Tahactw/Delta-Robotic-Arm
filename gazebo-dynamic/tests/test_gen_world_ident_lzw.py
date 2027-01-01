"""gen_world.py identifier lzw vs README.md anchors parity (#6858)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_LZW = [675, 0.75, 842]
CHAR_LZW = [1299, 0.469461510661, 1346]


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
    if "gen_world" in doc:
        errs.append("README.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/gen_world.py").read_text()
        self.d = (GD / "README.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nzzlzw = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
