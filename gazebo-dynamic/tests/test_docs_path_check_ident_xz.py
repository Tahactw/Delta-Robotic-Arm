"""docs_path_check.py identifier xz vs DOCS_AUDIT.md anchors parity (#7307)."""
import ast
import math
import unittest
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_XZ = [6.163365252891, 3, 103]
CHAR_XZ = [3.599480888465, 113, 116]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def xz(vals):
    n = len(vals)
    bits = 0
    matches = 0
    lits = 0
    for start in range(0, n, 65536):
        chunk = vals[start:start + 65536]
        m = len(chunk)
        i = 0
        state = 0
        lit_ctx = defaultdict(Counter)
        v = len(set(vals))
        cm = Counter()
        tot = Counter()
        bits += 40
        while i < m:
            best = 0
            for j in range(max(0, i - 4096), i):
                length = 0
                while i + length < m and chunk[j + length] == chunk[i + length] and length < 273:
                    length += 1
                if length > best:
                    best = length
            is_match = best >= 2
            p = (cm[state] + 0.5) / (tot[state] + 1)
            bits += -math.log2(p if is_match else 1 - p)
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
                bits += -math.log2((c[chunk[i]] + 0.5) / (sum(c.values()) + 0.5 * v))
                c[chunk[i]] += 1
                lits += 1
                state = 0
                i += 1
    return [round(bits / n, 12), matches, lits]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if xz(vals) != IDENT_XZ:
        errs.append("identifier xz profile drifted; update pin deliberately")
    if xz(list("".join(vals))) != CHAR_XZ:
        errs.append("identifier character xz profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzxz = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
