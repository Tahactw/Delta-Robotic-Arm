"""docs_path_check.py identifier stupid-backoff vs DOCS_AUDIT.md anchors parity (#6347)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_SBO = [3.496863489189, 3.503991204444, 3.322714055696]
CHAR_SBO = [3.080710102754, 3.080710102754, 3.080710102754]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def stupid_backoff(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    n = len(vals)
    plugin = sum(-(f / n) * math.log(f / n) for f in freq)

    def ent(alpha):
        raw = [f / n if f > 1 else alpha / v for f in freq]
        total = sum(raw)
        p = [x / total for x in raw]
        return sum(-x * math.log(x) for x in p)

    return [round(plugin, 12), round(ent(0.4), 12), round(ent(0.1), 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if stupid_backoff(vals) != IDENT_SBO:
        errs.append("identifier stupid-backoff profile drifted; update pin deliberately")
    if stupid_backoff(list("".join(vals))) != CHAR_SBO:
        errs.append("identifier character stupid-backoff profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzsbo = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
