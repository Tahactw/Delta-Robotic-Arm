"""docs_path_check.py identifier renyi vs DOCS_AUDIT.md anchors parity (#5567)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_RENYI = [3.737669618283, 3.618822926329, 3.496863489189, 3.269734242102, 3.091042453358, 2.649458491955]
CHAR_RENYI = [3.555348061489, 3.286044079447, 3.080710102754, 2.835395571067, 2.706131434591, 2.451259920986]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def renyi(vals):
    n = len(vals)
    p = [f / n for f in Counter(vals).values()]

    def h(q):
        if q == 1:
            return -sum(x * math.log(x) for x in p)
        return math.log(sum(x ** q for x in p)) / (1 - q)

    return [round(h(q), 12) for q in (0, 0.5, 1, 2, 3, 10)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if renyi(vals) != IDENT_RENYI:
        errs.append("identifier renyi profile drifted; update pin deliberately")
    if renyi(list("".join(vals))) != CHAR_RENYI:
        errs.append("identifier character renyi profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzrenyi = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
