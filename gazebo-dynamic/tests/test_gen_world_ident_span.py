"""gen_world.py identifier span vs README.md anchors parity (#5238)."""
import ast
import statistics
import unittest
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_SPAN = [362.494047619048, 320.0, 885, 30]
CHAR_SPAN = [2302.125, 2573.0, 2758, 1]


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
        self.assertTrue(errors(self.s + "\nzzspan = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
