"""gen_world.py identifier huffman vs README.md anchors parity (#6408)."""
import ast
import heapq
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_HUFF = [6.693162929101, 6.721111111111, 0.02794818201]
CHAR_HUFF = [4.728943804081, 4.763281532346, 0.034337728264]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def huffman(vals):
    freq = list(Counter(vals).values())
    n = len(vals)
    plugin = sum(-(f / n) * math.log2(f / n) for f in freq)
    heap = [(f, i, [i]) for i, f in enumerate(freq)]
    heapq.heapify(heap)
    depth = [0] * len(freq)
    tie = len(freq)
    while len(heap) > 1:
        a = heapq.heappop(heap)
        b = heapq.heappop(heap)
        for i in a[2] + b[2]:
            depth[i] += 1
        heapq.heappush(heap, (a[0] + b[0], tie, a[2] + b[2]))
        tie += 1
    avg = sum(f * d for f, d in zip(freq, depth)) / n
    return [round(plugin, 12), round(avg, 12), round(avg - plugin, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if huffman(vals) != IDENT_HUFF:
        errs.append("identifier huffman profile drifted; update pin deliberately")
    if huffman(list("".join(vals))) != CHAR_HUFF:
        errs.append("identifier character huffman profile drifted; update pin")
    if "gen_world" in doc:
        errs.append("README.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/gen_world.py").read_text()
        self.d = (GD / "README.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nzzhuff = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
