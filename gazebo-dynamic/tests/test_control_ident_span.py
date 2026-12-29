"""control.py identifier span vs CONTROL.md anchors parity (#5236)."""
import ast
import statistics
import unittest
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_SPAN = [419.267759562842, 435, 915, 30]
CHAR_SPAN = [3556.521739130435, 4785.0, 5126, 3]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def span(vals):
    pos = defaultdict(list)
    for i, v in enumerate(vals):
        pos[v].append(i)
    spans = [ps[-1] - ps[0] for ps in pos.values()]
    return [
        round(sum(spans) / len(spans), 12),
        round(statistics.median(spans), 12),
        max(spans),
        sum(1 for s in spans if s == 0),
    ]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if span(vals) != IDENT_SPAN:
        errs.append("identifier span profile drifted; update pin deliberately")
    if span(list("".join(vals))) != CHAR_SPAN:
        errs.append("identifier character span profile drifted; update pin")
    if "control" not in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/control.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nzzspan = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
