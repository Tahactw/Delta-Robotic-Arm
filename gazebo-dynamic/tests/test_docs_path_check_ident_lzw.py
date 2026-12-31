"""docs_path_check.py identifier lzw vs DOCS_AUDIT.md anchors parity (#6857)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_LZW = [107, 0.972727272727, 148]
CHAR_LZW = [308, 0.569316081331, 342]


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
    if "docs_path_check" in doc:
        errs.append("DOCS_AUDIT.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/docs_path_check.py").read_text()
        self.d = (GD / "DOCS_AUDIT.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nzzlzw = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
