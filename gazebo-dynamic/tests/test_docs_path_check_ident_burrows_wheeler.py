"""docs_path_check.py identifier burrows-wheeler vs DOCS_AUDIT.md anchors parity (#6497)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_BWT = [108, 20.1, 0.027272727273]
CHAR_BWT = [295, 5.467652495379, 0.458410351201]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def burrows_wheeler(vals):
    s = list(vals) + [None]
    uniq = sorted(set(x for x in s if x is not None))
    rank = {x: i + 1 for i, x in enumerate(uniq)}
    ranks = [0 if x is None else rank[x] for x in s]
    n = len(s)
    sa = list(range(n))
    k = 1
    while True:
        sa.sort(key=lambda i: (ranks[i], ranks[i + k] if i + k < n else -1))
        tmp = [0] * n
        for j in range(1, n):
            a, b = sa[j - 1], sa[j]
            left = (ranks[a], ranks[a + k] if a + k < n else -1)
            right = (ranks[b], ranks[b + k] if b + k < n else -1)
            tmp[b] = tmp[a] + (left < right)
        ranks = tmp
        if ranks[sa[-1]] == n - 1:
            break
        k *= 2
    last = [s[i - 1] for i in sa]
    alpha = sorted(set(vals))
    mtf = []
    for x in last:
        if x is None:
            continue
        idx = alpha.index(x)
        mtf.append(idx)
        alpha.pop(idx)
        alpha.insert(0, x)
    runs = 1 + sum(1 for a, b in zip(last, last[1:]) if a != b)
    return [runs, round(sum(mtf) / len(mtf), 12), round(sum(1 for x in mtf if x == 0) / len(mtf), 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if burrows_wheeler(vals) != IDENT_BWT:
        errs.append("identifier burrows-wheeler profile drifted; update pin deliberately")
    if burrows_wheeler(list("".join(vals))) != CHAR_BWT:
        errs.append("identifier character burrows-wheeler profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzbwt = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
