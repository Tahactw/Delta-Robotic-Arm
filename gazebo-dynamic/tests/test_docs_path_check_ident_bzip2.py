"""docs_path_check.py identifier bzip2 vs DOCS_AUDIT.md anchors parity (#7277)."""
import ast
import heapq
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_BZIP2 = [5.190909090909, 110, 2]
CHAR_BZIP2 = [3.523105360444, 399, 104]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def bzip2(vals):
    syms = sorted(set(vals))
    code = {s: i + 1 for i, s in enumerate(syms)}
    a = [code[v] for v in vals] + [0]
    n = len(a)
    sa = list(range(n))
    rank = a[:]
    tmp = [0] * n
    k = 1
    while True:
        sa.sort(key=lambda i: (rank[i], rank[(i + k) % n]))
        tmp[sa[0]] = 0
        for idx in range(1, n):
            p, c = sa[idx - 1], sa[idx]
            tmp[c] = tmp[p] + ((rank[p], rank[(p + k) % n]) < (rank[c], rank[(c + k) % n]))
        rank = tmp[:]
        if rank[sa[-1]] == n - 1:
            break
        k *= 2
    last = [a[(i - 1) % n] for i in sa]
    mtf = list(range(len(syms) + 1))
    idxs = []
    for x in last:
        p = mtf.index(x)
        idxs.append(p)
        mtf.insert(0, mtf.pop(p))
    toks = []
    i = 0
    while i < len(idxs):
        if idxs[i] == 0:
            j = i
            while j < len(idxs) and idxs[j] == 0:
                j += 1
            toks.append(("R", j - i))
            i = j
        else:
            toks.append(("S", idxs[i]))
            i += 1
    counts = Counter(toks)
    heap = []
    c = 0
    for s, f in counts.items():
        heapq.heappush(heap, (f, c, [s]))
        c += 1
    lengths = {s: 0 for s in counts}
    if len(heap) == 1:
        lengths[list(counts)[0]] = 1
    while len(heap) > 1:
        f1, _, g1 = heapq.heappop(heap)
        f2, _, g2 = heapq.heappop(heap)
        for s in g1 + g2:
            lengths[s] += 1
        heapq.heappush(heap, (f1 + f2, c, g1 + g2))
        c += 1
    bits = sum(counts[s] * lengths[s] for s in counts)
    return [round(bits / len(vals), 12), len(toks), sum(1 for t in toks if t[0] == "R")]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if bzip2(vals) != IDENT_BZIP2:
        errs.append("identifier bzip2 profile drifted; update pin deliberately")
    if bzip2(list("".join(vals))) != CHAR_BZIP2:
        errs.append("identifier character bzip2 profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzbzip2 = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
