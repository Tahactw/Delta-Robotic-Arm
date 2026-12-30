"""docs_path_check.py identifier grassberger vs DOCS_AUDIT.md anchors parity (#5987)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_GRASS = [3.496863489189, 3.66181645578, 0.164952966592]
CHAR_GRASS = [3.080710102754, 3.094008599909, 0.013298497155]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def psi(n):
    return -0.5772156649015329 + sum(1 / k for k in range(1, n))


def grassberger(vals):
    freq = list(Counter(vals).values())
    n = len(vals)
    plugin = sum(-(f / n) * math.log(f / n) for f in freq)
    est = psi(n) - sum(f * (psi(f) + ((-1) ** f) / (f + 1)) for f in freq) / n
    return [round(plugin, 12), round(est, 12), round(est - plugin, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if grassberger(vals) != IDENT_GRASS:
        errs.append("identifier grassberger profile drifted; update pin deliberately")
    if grassberger(list("".join(vals))) != CHAR_GRASS:
        errs.append("identifier character grassberger profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzgrass = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
