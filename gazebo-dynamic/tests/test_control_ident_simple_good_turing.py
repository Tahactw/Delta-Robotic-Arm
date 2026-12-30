"""control.py identifier simple-good-turing vs CONTROL.md anchors parity (#6376)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_SGT = [4.556356785266, 4.522415641417, -1.094846169877]
CHAR_SGT = [3.038151710886, 3.052797070503, -0.137125694504]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def simple_good_turing(vals):
    freq = list(Counter(vals).values())
    n = len(vals)
    plugin = sum(-(f / n) * math.log(f / n) for f in freq)
    counts = Counter(freq)
    pts = [(math.log(r), math.log(counts[r])) for r in sorted(counts)]
    mx = sum(x for x, y in pts) / len(pts)
    my = sum(y for x, y in pts) / len(pts)
    slope = sum((x - mx) * (y - my) for x, y in pts) / sum((x - mx) ** 2 for x, y in pts)

    def nrhat(r):
        return math.exp(my + slope * (math.log(r) - mx))

    def rstar(r):
        if r <= 5 and counts.get(r + 1, 0) > 0:
            gt = (r + 1) * counts[r + 1] / counts[r]
            sm = (r + 1) * nrhat(r + 1) / nrhat(r)
            thresh = 1.65 * math.sqrt(
                (r + 1) ** 2 * counts[r + 1] / counts[r] ** 2 * (1 + counts[r + 1] / counts[r])
            )
            return gt if abs(gt - sm) > thresh else sm
        return (r + 1) * nrhat(r + 1) / nrhat(r)

    p0 = counts.get(1, 0) / n
    raw = [rstar(f) / n for f in freq]
    total = sum(raw)
    p = [x / total * (1 - p0) for x in raw]
    ent = sum(-x * math.log(x) for x in p if x > 0)
    return [round(plugin, 12), round(ent, 12), round(slope, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if simple_good_turing(vals) != IDENT_SGT:
        errs.append("identifier simple-good-turing profile drifted; update pin deliberately")
    if simple_good_turing(list("".join(vals))) != CHAR_SGT:
        errs.append("identifier character simple-good-turing profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzsgt = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
