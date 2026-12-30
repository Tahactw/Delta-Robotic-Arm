"""docs_path_check.py identifier perks vs DOCS_AUDIT.md anchors parity (#6197)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_PERKS = [3.496863489189, 3.333473017594, -0.163390471594]
CHAR_PERKS = [3.080710102754, 3.052352247944, -0.02835785481]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def psi(x):
    r = 0
    while x < 10:
        r -= 1 / x
        x += 1
    return r + math.log(x) - 1 / (2 * x) - 1 / (12 * x * x) + 1 / (120 * x ** 4)


def perks(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    n = len(vals)
    plugin = sum(-(f / n) * math.log(f / n) for f in freq)
    total = n + 1
    est = psi(total + 1) - sum(((f + 1 / v) / total) * psi(f + 1 / v + 1) for f in freq)
    return [round(plugin, 12), round(est, 12), round(est - plugin, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if perks(vals) != IDENT_PERKS:
        errs.append("identifier perks profile drifted; update pin deliberately")
    if perks(list("".join(vals))) != CHAR_PERKS:
        errs.append("identifier character perks profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzperks = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
