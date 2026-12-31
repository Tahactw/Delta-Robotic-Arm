"""control.py identifier ace vs CONTROL.md anchors parity (#5656)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_ACE = [169, 14, 609, 0.950738916256, 0.189613444232, 225.461494462585]
CHAR_ACE = [17, 29, 62, 0.951612903226, 0.161989441512, 49.758252056833]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def ace(vals, k=10):
    freq = list(Counter(vals).values())
    v = len(freq)
    rare = [f for f in freq if f <= k]
    srare = len(rare)
    sabund = v - srare
    nrare = sum(rare)
    f1 = sum(1 for f in freq if f == 1)
    c = 1 - f1 / nrare if nrare else 1
    if c:
        gamma2 = max(
            srare / c
            * sum(i * (i - 1) * sum(1 for f in freq if f == i) for i in range(1, k + 1))
            / (nrare * (nrare - 1))
            - 1,
            0,
        )
        est = sabund + srare / c + srare / c * gamma2
    else:
        gamma2 = 0
        est = v
    return [srare, sabund, nrare, round(c, 12), round(gamma2, 12), round(est, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if ace(vals) != IDENT_ACE:
        errs.append("identifier ace profile drifted; update pin deliberately")
    if ace(list("".join(vals))) != CHAR_ACE:
        errs.append("identifier character ace profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzace = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
