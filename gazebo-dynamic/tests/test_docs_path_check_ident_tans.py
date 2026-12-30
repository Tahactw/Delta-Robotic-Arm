"""docs_path_check.py identifier tans vs DOCS_AUDIT.md anchors parity (#6677)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_TANS = [5.045098997346, 904, 0.8828125]
CHAR_TANS = [4.444810958468, 751, 0.7333984375]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def tans(vals):
    table_size = 1024
    counts = Counter(vals)
    n = len(vals)
    q = {x: max(1, round(counts[x] / n * table_size)) for x in counts}
    while sum(q.values()) > table_size:
        x = max(q, key=lambda k: q[k])
        q[x] -= 1
    while sum(q.values()) < table_size:
        x = max(counts, key=lambda k: counts[k] / n * table_size - q[k])
        q[x] += 1
    bits = sum(-math.log2(q[x] / table_size) for x in vals)
    table = [None] * table_size
    step = (table_size >> 1) + (table_size >> 3) + 3
    pos = 0
    for x in sorted(q):
        for _ in range(q[x]):
            while table[pos] is not None:
                pos = (pos + 1) % table_size
            table[pos] = x
            pos = (pos + step) % table_size
    runs = 1 + sum(1 for a, b in zip(table, table[1:]) if a != b)
    return [round(bits / n, 12), runs, round(runs / table_size, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if tans(vals) != IDENT_TANS:
        errs.append("identifier tans profile drifted; update pin deliberately")
    if tans(list("".join(vals))) != CHAR_TANS:
        errs.append("identifier character tans profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzztans = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
