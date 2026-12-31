"""gen_world.py identifier chao-lee vs README.md anchors parity (#5838)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_CL = [30, 0.966666666667, 1.401442215488, 217.286137722056]
CHAR_CL = [1, 0.999638597759, 1.244609552311, 49.262413098787]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def chao_lee(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    n = len(vals)
    f1 = sum(1 for f in freq if f == 1)
    c = 1 - f1 / n
    gamma2 = max(v / c * sum(f * (f - 1) for f in freq) / (n * (n - 1)) - 1, 0)
    est = v / c + n * (1 - c) / c * gamma2
    return [f1, round(c, 12), round(gamma2, 12), round(est, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if chao_lee(vals) != IDENT_CL:
        errs.append("identifier chao-lee profile drifted; update pin deliberately")
    if chao_lee(list("".join(vals))) != CHAR_CL:
        errs.append("identifier character chao-lee profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzcl = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
