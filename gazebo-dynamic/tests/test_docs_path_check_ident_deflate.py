"""docs_path_check.py identifier deflate vs DOCS_AUDIT.md anchors parity (#6917)."""
import ast
import heapq
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_DEFLATE = [5.118181818182, 108, 43]
CHAR_DEFLATE = [2.279112754159, 260, 43]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def deflate(vals):
    window = 4096
    n = len(vals)
    i = 0
    toks = []
    while i < n:
        best = 0
        for j in range(max(0, i - window), i):
            length = 0
            while i + length < n and vals[j + length] == vals[i + length] and length < 18:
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
    heap = [(c, i, [s]) for i, (s, c) in enumerate(counts.items())]
    heapq.heapify(heap)
    lengths = Counter()
    nxt = len(heap)
    if len(heap) == 1:
        lengths[heap[0][2][0]] = 1
    while len(heap) > 1:
        w1, _, s1 = heapq.heappop(heap)
        w2, _, s2 = heapq.heappop(heap)
        for s in s1 + s2:
            lengths[s] += 1
        heapq.heappush(heap, (w1 + w2, nxt, s1 + s2))
        nxt += 1
    bits = sum(lengths[t] for t in toks) + 7
    return [round(bits / n, 12), len(toks), len(counts)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if deflate(vals) != IDENT_DEFLATE:
        errs.append("identifier deflate profile drifted; update pin deliberately")
    if deflate(list("".join(vals))) != CHAR_DEFLATE:
        errs.append("identifier character deflate profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzdeflate = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
