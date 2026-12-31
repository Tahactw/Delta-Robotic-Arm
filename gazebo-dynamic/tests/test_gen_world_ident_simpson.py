"""gen_world.py identifier simpson vs README.md anchors parity (#5538)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_SIMP = [0.014913580247, 0.985086419753, 67.05298013245, 0.013817822272]
CHAR_SIMP = [0.047090307067, 0.952909692933, 21.235792720303, 0.046745798862]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def simpson(vals):
    n = len(vals)
    freq = list(Counter(vals).values())
    d = sum((f / n) ** 2 for f in freq)
    du = sum(f * (f - 1) for f in freq) / (n * (n - 1))
    return [round(d, 12), round(1 - d, 12), round(1 / d, 12), round(du, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if simpson(vals) != IDENT_SIMP:
        errs.append("identifier simpson profile drifted; update pin deliberately")
    if simpson(list("".join(vals))) != CHAR_SIMP:
        errs.append("identifier character simpson profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzsimp = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
