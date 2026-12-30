"""gen_world.py identifier brunet vs README.md anchors parity (#5418)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_BRUNET = [16.739816047417, 30, 0.178571428571]
CHAR_BRUNET = [58.699753491844, 1, 0.020833333333]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def brunet(vals):
    n = len(vals)
    v = len(set(vals))
    hap = sum(1 for f in Counter(vals).values() if f == 1)
    return [round(n ** (v ** -0.172), 12), hap, round(hap / v, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if brunet(vals) != IDENT_BRUNET:
        errs.append("identifier brunet profile drifted; update pin deliberately")
    if brunet(list("".join(vals))) != CHAR_BRUNET:
        errs.append("identifier character brunet profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzbrunet = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
