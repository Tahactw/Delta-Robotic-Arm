"""gen_world.py identifier yule vs README.md anchors parity (#5358)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_YULE = [138.024691358025, 0.007245080501, 12080]
CHAR_YULE = [467.289048258236, 0.002140003075, 360537]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def yule(vals):
    n = len(vals)
    s2 = sum(f * f for f in Counter(vals).values())
    k = 10000 * (s2 - n) / (n * n)
    return [round(k, 12), round(1 / k, 12), s2]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if yule(vals) != IDENT_YULE:
        errs.append("identifier yule profile drifted; update pin deliberately")
    if yule(list("".join(vals))) != CHAR_YULE:
        errs.append("identifier character yule profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzyule = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
