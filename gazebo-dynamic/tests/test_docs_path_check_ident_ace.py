"""docs_path_check.py identifier ace vs DOCS_AUDIT.md anchors parity (#5657)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_ACE = [42, 0, 110, 0.872727272727, 0.404816513761, 67.606794724771]
CHAR_ACE = [19, 16, 79, 1.0, 0.190197987666, 38.61376176566]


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
        self.assertTrue(errors(self.s + "\nzzace = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
