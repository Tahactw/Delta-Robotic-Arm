"""docs_path_check.py identifier zstd vs DOCS_AUDIT.md anchors parity (#6977)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_ZSTD = [5.045098997346, 110, 0]
CHAR_ZSTD = [3.073488173825, 269, 45]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def zstd(vals):
    window = 8192
    n = len(vals)
    i = 0
    seqs = []
    lits = []
    while i < n:
        best = 0
        for j in range(max(0, i - window), i):
            length = 0
            while i + length < n and vals[j + length] == vals[i + length] and length < 64:
                length += 1
            if length > best:
                best = length
        if best >= 4:
            seqs.append(best)
            i += best
        else:
            lits.append(vals[i])
            i += 1

    def fse_bits(items):
        if not items:
            return 0
        counts = Counter(items)
        m = len(items)
        table = 1024
        q = {x: max(1, round(counts[x] / m * table)) for x in counts}
        while sum(q.values()) > table:
            x = max(q, key=lambda k: q[k])
            q[x] -= 1
        while sum(q.values()) < table:
            x = max(counts, key=lambda k: counts[k] / m * table - q[k])
            q[x] += 1
        return sum(-math.log2(q[x] / table) for x in items)

    bits = fse_bits(lits) + fse_bits(seqs) + len(seqs) * 8
    return [round(bits / n, 12), len(lits), len(seqs)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if zstd(vals) != IDENT_ZSTD:
        errs.append("identifier zstd profile drifted; update pin deliberately")
    if zstd(list("".join(vals))) != CHAR_ZSTD:
        errs.append("identifier character zstd profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzzstd = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
