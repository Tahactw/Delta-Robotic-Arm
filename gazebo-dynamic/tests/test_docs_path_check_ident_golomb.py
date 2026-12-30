"""docs_path_check.py identifier golomb vs DOCS_AUDIT.md anchors parity (#6707)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_GOLOMB = [9, 5.2, 12.681818181818]
CHAR_GOLOMB = [6, 4.513863216266, 7.685767097967]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def golomb(vals):
    counts = Counter(vals)
    rank = {x: i for i, x in enumerate(sorted(counts, key=lambda k: (-counts[k], k)))}
    best = None
    for m in range(1, 65):
        b = math.ceil(math.log2(m)) if m > 1 else 0
        cutoff = (1 << b) - m
        total = 0
        for x in vals:
            q, rem = divmod(rank[x], m)
            total += q + 1 + (b - 1 if rem < cutoff else b)
        avg = total / len(vals)
        if best is None or avg < best[1]:
            best = [m, round(avg, 12), round(sum(rank[x] for x in vals) / len(vals), 12)]
    return best


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if golomb(vals) != IDENT_GOLOMB:
        errs.append("identifier golomb profile drifted; update pin deliberately")
    if golomb(list("".join(vals))) != CHAR_GOLOMB:
        errs.append("identifier character golomb profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzgolomb = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
