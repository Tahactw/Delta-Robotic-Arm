"""docs_path_check.py identifier dmc vs DOCS_AUDIT.md anchors parity (#6614)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_DMC = [5.407210574478, 43, 1]
CHAR_DMC = [4.527269217204, 156, 121]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def dmc(vals):
    alpha = sorted(set(vals))
    v = len(alpha)
    idx = {x: i for i, x in enumerate(alpha)}
    states = [Counter() for _ in alpha]
    trans = [dict(idx) for _ in alpha]
    state = 0
    bits = 0
    clones = 0
    for x in vals:
        c = states[state]
        total = sum(c.values())
        p = (c[x] + 0.5) / (total + 0.5 * v)
        bits += -math.log2(p)
        nxt = trans[state][x]
        if c[x] >= 2 and total >= 4:
            clones += 1
            clone = len(states)
            states.append(Counter({x: 1}))
            trans.append(dict(trans[nxt]))
            trans[state][x] = clone
            nxt = clone
        c[x] += 1
        state = nxt
    n = len(vals)
    return [round(bits / n, 12), len(states), clones]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if dmc(vals) != IDENT_DMC:
        errs.append("identifier dmc profile drifted; update pin deliberately")
    if dmc(list("".join(vals))) != CHAR_DMC:
        errs.append("identifier character dmc profile drifted; update pin")
    if "docs_path_check" in doc:
        errs.append("DOCS_AUDIT.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/docs_path_check.py").read_text()
        self.d = (GD / "DOCS_AUDIT.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nzzdmc = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
