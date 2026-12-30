"""gen_world.py identifier lmoment vs README.md anchors parity (#4908)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_LM = [5.357142857143, 2.762760193898, 0.516350723056, 0.324235942998]
CHAR_LM = [57.645833333333, 34.452570921986, 0.39728803816, 0.116996537892]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def lmoments(vals):
    x = sorted(Counter(vals).values())
    n = len(x)
    b = [
        sum(x[i] * (i / (n - 1)) ** r for i in range(n)) / n if r else sum(x) / n
        for r in range(4)
    ]
    l1 = b[0]
    l2 = 2 * b[1] - b[0]
    l3 = 6 * b[2] - 6 * b[1] + b[0]
    l4 = 20 * b[3] - 30 * b[2] + 12 * b[1] - b[0]
    return [round(l1, 12), round(l2, 12), round(l3 / l2, 12), round(l4 / l2, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if lmoments(vals) != IDENT_LM:
        errs.append("identifier lmoment profile drifted; update pin deliberately")
    if lmoments(list("".join(vals))) != CHAR_LM:
        errs.append("identifier character lmoment profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzlm = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
