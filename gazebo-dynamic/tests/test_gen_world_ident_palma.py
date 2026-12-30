"""gen_world.py identifier palma vs README.md anchors parity (#4668)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_PALMA = [0.388888888889, 0.115555555556, 3.365384615385]
CHAR_PALMA = [0.292735814962, 0.043729671124, 6.694214876033]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def palma(vals):
    freq = sorted(Counter(vals).values())
    n = len(freq)
    s = sum(freq)
    top = sum(freq[-max(1, int(n * 0.1)):]) / s
    bot = sum(freq[:max(1, int(n * 0.4))]) / s
    return [round(top, 12), round(bot, 12), round(top / bot, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if palma(vals) != IDENT_PALMA:
        errs.append("identifier palma ratio drifted; update pin deliberately")
    if palma(list("".join(vals))) != CHAR_PALMA:
        errs.append("identifier character palma ratio drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzpalma = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
