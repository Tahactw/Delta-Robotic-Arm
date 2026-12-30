"""control.py identifier burstiness vs CONTROL.md anchors parity (#5206)."""
import ast
import statistics
import unittest
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_BURST = [780, 98.366666666667, 144.820619075468, 0.191021303877, 780]
CHAR_BURST = [5086, 32.166732206056, 109.017427825189, 0.544329446038, 3203]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def burstiness(vals):
    pos = defaultdict(list)
    for i, v in enumerate(vals):
        pos[v].append(i)
    gaps = [b - a for ps in pos.values() for a, b in zip(ps, ps[1:])]
    m = sum(gaps) / len(gaps)
    sd = statistics.pstdev(gaps)
    return [len(gaps), round(m, 12), round(sd, 12), round((sd - m) / (sd + m), 12), max(gaps)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if burstiness(vals) != IDENT_BURST:
        errs.append("identifier burstiness profile drifted; update pin deliberately")
    if burstiness(list("".join(vals))) != CHAR_BURST:
        errs.append("identifier character burstiness profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzburst = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
