"""gen_world.py identifier lempel-ziv vs README.md anchors parity (#6468)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_LZ = [477, 0.53, 8.633786325756]
CHAR_LZ = [973, 0.351644380195, 5.454446879698]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def lempel_ziv(vals):
    seen = set()
    phrases = 0
    cur = ()
    for x in vals:
        cur = cur + (x,)
        if cur not in seen:
            seen.add(cur)
            phrases += 1
            cur = ()
    if cur:
        phrases += 1
    n = len(vals)
    v = len(set(vals))
    bits = phrases * (math.log2(max(phrases, 1)) + math.log2(max(v, 1)))
    return [phrases, round(phrases / n, 12), round(bits / n, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if lempel_ziv(vals) != IDENT_LZ:
        errs.append("identifier lempel-ziv profile drifted; update pin deliberately")
    if lempel_ziv(list("".join(vals))) != CHAR_LZ:
        errs.append("identifier character lempel-ziv profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzlz = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
