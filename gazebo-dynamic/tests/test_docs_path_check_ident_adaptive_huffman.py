"""docs_path_check.py identifier adaptive-huffman vs DOCS_AUDIT.md anchors parity (#6797)."""
import ast
import heapq
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_ADAPTIVE_HUFFMAN = [6.836363636364, 42, 6]
CHAR_ADAPTIVE_HUFFMAN = [4.86876155268, 35, 6]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def adaptive_huffman(vals):
    v = len(set(vals))
    fixed = math.ceil(math.log2(v))
    counts = Counter()
    bits = 0
    escapes = 0
    for x in vals:
        items = [(c, i, s) for i, (s, c) in enumerate(counts.items())] + [(1, len(counts), None)]
        if len(items) == 1:
            lengths = {None: 0}
        else:
            heap = [(w, i, [s]) for w, i, s in items]
            heapq.heapify(heap)
            lengths = Counter()
            nxt = len(items)
            while len(heap) > 1:
                w1, _, s1 = heapq.heappop(heap)
                w2, _, s2 = heapq.heappop(heap)
                for s in s1 + s2:
                    lengths[s] += 1
                heapq.heappush(heap, (w1 + w2, nxt, s1 + s2))
                nxt += 1
        if x in counts:
            bits += lengths[x]
        else:
            escapes += 1
            bits += lengths[None] + fixed
        counts[x] += 1
    n = len(vals)
    return [round(bits / n, 12), escapes, fixed]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if adaptive_huffman(vals) != IDENT_ADAPTIVE_HUFFMAN:
        errs.append("identifier adaptive-huffman profile drifted; update pin deliberately")
    if adaptive_huffman(list("".join(vals))) != CHAR_ADAPTIVE_HUFFMAN:
        errs.append("identifier character adaptive-huffman profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzah = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
