"""gen_world.py identifier context-tree-weighting vs README.md anchors parity (#6558)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_CTW = [6.733855727693, 745, 6060.470154923428]
CHAR_CTW = [4.231711521874, 561, 11709.145781026074]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def context_tree_weighting(vals):
    v = len(set(vals))
    nodes = {}

    def node(ctx):
        return nodes.setdefault(ctx, Counter())

    bits = 0
    hist = []
    for x in vals:
        ctxs = [
            (),
            (hist[-1],) if hist else (None,),
            tuple(hist[-2:]) if len(hist) >= 2 else (None, None),
        ]
        ps = []
        for ctx in ctxs:
            c = node(ctx)
            total = sum(c.values())
            ps.append((c[x] + 0.5) / (total + 0.5 * v))
        p = 0.25 * ps[0] + 0.35 * ps[1] + 0.4 * ps[2]
        bits += -math.log2(p)
        for ctx in ctxs:
            node(ctx)[x] += 1
        hist.append(x)
    n = len(vals)
    return [round(bits / n, 12), len(nodes), round(bits, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if context_tree_weighting(vals) != IDENT_CTW:
        errs.append("identifier context-tree-weighting profile drifted; update pin deliberately")
    if context_tree_weighting(list("".join(vals))) != CHAR_CTW:
        errs.append("identifier character context-tree-weighting profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzctw = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
