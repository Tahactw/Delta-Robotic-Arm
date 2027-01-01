"""docs_path_check.py identifier katz-backoff vs DOCS_AUDIT.md anchors parity (#6317)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_KATZ = [3.496863489189, 3.67371977821, 0.020753588517]
CHAR_KATZ = [3.080710102754, 3.395730167218, 0.021620015844]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def katz_backoff(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    n = len(vals)
    plugin = sum(-(f / n) * math.log(f / n) for f in freq)
    discount = 0.75
    cutoff = 5
    seen = [f for f in freq if f > cutoff]
    mass = sum(discount * f / n for f in seen)
    alpha = (1 - mass) / max(v - len(seen), 1)
    p = [discount * f / n if f > cutoff else alpha for f in freq]
    ent = sum(-x * math.log(x) for x in p)
    return [round(plugin, 12), round(ent, 12), round(alpha, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if katz_backoff(vals) != IDENT_KATZ:
        errs.append("identifier katz-backoff profile drifted; update pin deliberately")
    if katz_backoff(list("".join(vals))) != CHAR_KATZ:
        errs.append("identifier character katz-backoff profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzkatz = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
