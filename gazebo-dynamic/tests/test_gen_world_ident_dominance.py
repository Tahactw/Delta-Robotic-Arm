"""gen_world.py identifier dominance vs README.md anchors parity (#4998)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_DOM = [0.048888888889, 0.126666666667, 0.184444444444, 0.301111111111, 0.437777777778]
CHAR_DOM = [0.086375135526, 0.228767618359, 0.34875316227, 0.600650524033, 0.883267076256]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def dominance(vals):
    x = sorted(Counter(vals).values(), reverse=True)
    s = sum(x)
    return [round(sum(x[:k]) / s, 12) for k in (1, 3, 5, 10, 20)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if dominance(vals) != IDENT_DOM:
        errs.append("identifier dominance profile drifted; update pin deliberately")
    if dominance(list("".join(vals))) != CHAR_DOM:
        errs.append("identifier character dominance profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzdom = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
