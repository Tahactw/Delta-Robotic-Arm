"""docs_path_check.py identifier gzip vs DOCS_AUDIT.md anchors parity (#7337)."""
import ast
import heapq
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_GZIP = [5.845454545455, 108, 1]
CHAR_GZIP = [2.426987060998, 260, 74]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def gzip(vals):
    n = len(vals)
    i = 0
    toks = []
    while i < n:
        best = 0
        for j in range(max(0, i - 32768), i):
            length = 0
            while i + length < n and vals[j + length] == vals[i + length] and length < 258:
                length += 1
            if length > best:
                best = length
        if best >= 3:
            toks.append(("M", best))
            i += best
        else:
            toks.append(("L", vals[i]))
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
    bits = sum(counts[s] * lengths[s] for s in counts) + 87
    return [round(bits / n, 12), len(toks), sum(1 for t in toks if t[0] == "M")]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if gzip(vals) != IDENT_GZIP:
        errs.append("identifier gzip profile drifted; update pin deliberately")
    if gzip(list("".join(vals))) != CHAR_GZIP:
        errs.append("identifier character gzip profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzgzip = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
