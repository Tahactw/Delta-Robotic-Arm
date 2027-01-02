"""control.py identifier elias vs CONTROL.md anchors parity (#6766)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_ELIAS = [8.676012461059, 8.131879543094, 9.126687435099]
CHAR_ELIAS = [5.337100545596, 5.810405300078, 5.857950116913]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def elias(vals):
    counts = Counter(vals)
    rank = {x: i + 1 for i, x in enumerate(sorted(counts, key=lambda k: (-counts[k], k)))}

    def gamma(r):
        return 2 * (r.bit_length() - 1) + 1

    def delta(r):
        return gamma(r.bit_length()) + r.bit_length() - 1

    def omega(r):
        length = 1
        n = r
        while n > 1:
            b = n.bit_length()
            length += b
            n = b - 1
        return length

    n = len(vals)
    return [
        round(sum(gamma(rank[x]) for x in vals) / n, 12),
        round(sum(delta(rank[x]) for x in vals) / n, 12),
        round(sum(omega(rank[x]) for x in vals) / n, 12),
    ]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if elias(vals) != IDENT_ELIAS:
        errs.append("identifier elias profile drifted; update pin deliberately")
    if elias(list("".join(vals))) != CHAR_ELIAS:
        errs.append("identifier character elias profile drifted; update pin")
    if "control" not in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/control.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nzzelias = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
