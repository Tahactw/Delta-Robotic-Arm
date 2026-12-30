"""docs_path_check.py identifier lzma vs DOCS_AUDIT.md anchors parity (#7097)."""
import ast
import math
import unittest
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_LZMA = [5.799728889255, 3, 103]
CHAR_LZMA = [3.525543735046, 113, 116]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def lzma(vals):
    n = len(vals)
    i = 0
    state = 0
    lit_ctx = defaultdict(Counter)
    v = len(set(vals))
    bits = 0
    matches = 0
    lits = 0
    cm = Counter()
    tot = Counter()
    while i < n:
        best = 0
        for j in range(max(0, i - 4096), i):
            length = 0
            while i + length < n and vals[j + length] == vals[i + length] and length < 273:
                length += 1
            if length > best:
                best = length
        is_match = best >= 2
        p_match = (cm[state] + 0.5) / (tot[state] + 1)
        bits += -math.log2(p_match if is_match else 1 - p_match)
        if is_match:
            cm[state] += 1
        tot[state] += 1
        if is_match:
            matches += 1
            bits += math.log2(best) + 8
            state = 1
            i += best
        else:
            c = lit_ctx[state]
            bits += -math.log2((c[vals[i]] + 0.5) / (sum(c.values()) + 0.5 * v))
            c[vals[i]] += 1
            lits += 1
            state = 0
            i += 1
    return [round(bits / n, 12), matches, lits]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if lzma(vals) != IDENT_LZMA:
        errs.append("identifier lzma profile drifted; update pin deliberately")
    if lzma(list("".join(vals))) != CHAR_LZMA:
        errs.append("identifier character lzma profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzlzma = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
