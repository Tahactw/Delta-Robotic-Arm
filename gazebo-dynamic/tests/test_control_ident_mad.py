"""control.py identifier mad vs CONTROL.md anchors parity (#4786)."""
import ast
import statistics
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_MAD = [3, 2, 2.9652, 3.843411269372]
CHAR_MAD = [40.5, 37.5, 55.5975, 120.544423440454]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def mad(vals):
    x = list(Counter(vals).values())
    med = statistics.median(x)
    m = statistics.median([abs(v - med) for v in x])
    mean_ad = sum(abs(v - sum(x) / len(x)) for v in x) / len(x)
    return [round(med, 12), round(m, 12), round(1.4826 * m, 12), round(mean_ad, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if mad(vals) != IDENT_MAD:
        errs.append("identifier mad profile drifted; update pin deliberately")
    if mad(list("".join(vals))) != CHAR_MAD:
        errs.append("identifier character mad profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzmad = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
