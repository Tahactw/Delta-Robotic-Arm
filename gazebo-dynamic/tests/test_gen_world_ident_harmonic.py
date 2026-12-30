"""gen_world.py identifier harmonic vs README.md anchors parity (#4848)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_HARM = [2.417119693964, 3.396523612651, 5.357142857143, 8.479667558623]
CHAR_HARM = [8.868177019821, 24.12106843852, 57.645833333333, 86.667107370674]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def harmonic(vals):
    x = list(Counter(vals).values())
    n = len(x)
    return [
        round(n / sum(1 / v for v in x), 12),
        round(math.exp(sum(math.log(v) for v in x) / n), 12),
        round(sum(x) / n, 12),
        round(math.sqrt(sum(v * v for v in x) / n), 12),
    ]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if harmonic(vals) != IDENT_HARM:
        errs.append("identifier harmonic profile drifted; update pin deliberately")
    if harmonic(list("".join(vals))) != CHAR_HARM:
        errs.append("identifier character harmonic profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzharm = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
