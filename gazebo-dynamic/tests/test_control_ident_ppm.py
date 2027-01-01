"""control.py identifier ppm vs CONTROL.md anchors parity (#6526)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_PPM = [6.800093642053, 698, 0.72481827622]
CHAR_PPM = [3.843289361965, 475, 0.092556508184]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def ppm(vals):
    v = len(set(vals))
    ctx = {}
    glob = Counter()
    bits = 0
    escapes = 0
    prev = None
    for x in vals:
        c = ctx.setdefault(prev, Counter())
        total = sum(c.values())
        distinct = len(c)
        if c[x] > 0:
            p = c[x] / (total + distinct)
        else:
            escapes += 1
            p_esc = distinct / (total + distinct) if total else 1
            gt = sum(glob.values())
            p0 = (glob[x] + 0.5) / (gt + 0.5 * v) if gt else 1 / v
            p = p_esc * p0
        bits += -math.log2(p)
        c[x] += 1
        glob[x] += 1
        prev = x
    n = len(vals)
    return [round(bits / n, 12), escapes, round(escapes / n, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if ppm(vals) != IDENT_PPM:
        errs.append("identifier ppm profile drifted; update pin deliberately")
    if ppm(list("".join(vals))) != CHAR_PPM:
        errs.append("identifier character ppm profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzppm = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
