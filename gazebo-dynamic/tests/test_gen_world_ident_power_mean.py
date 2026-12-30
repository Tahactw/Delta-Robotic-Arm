"""gen_world.py identifier power-mean vs README.md anchors parity (#4878)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_PM = [1.927909498559, 2.417119693964, 3.396523612651, 5.357142857143, 8.479667558623, 12.022938926762]
CHAR_PM = [4.779081210918, 8.868177019821, 24.12106843852, 57.645833333333, 86.667107370674, 106.769809561206]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def power_means(vals):
    x = list(Counter(vals).values())
    n = len(x)
    out = []
    for p in (-2, -1, 0, 1, 2, 3):
        if p == 0:
            out.append(round(math.exp(sum(math.log(v) for v in x) / n), 12))
        else:
            out.append(round((sum(v ** p for v in x) / n) ** (1 / p), 12))
    return out


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if power_means(vals) != IDENT_PM:
        errs.append("identifier power-mean profile drifted; update pin deliberately")
    if power_means(list("".join(vals))) != CHAR_PM:
        errs.append("identifier character power-mean profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzpm = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
