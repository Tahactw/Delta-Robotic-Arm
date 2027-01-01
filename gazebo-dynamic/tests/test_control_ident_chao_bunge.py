"""control.py identifier chao-bunge vs CONTROL.md anchors parity (#5746)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_CB = [30, 41, 1.245762711864, 193.975609756098, 3087, 2478]
CHAR_CB = [3, 1, 1.252032520325, 50.5, 308, 246]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def chao_bunge(vals, k=10):
    freq = list(Counter(vals).values())
    v = len(freq)
    fk = {i: sum(1 for f in freq if f == i) for i in range(1, k + 1)}
    num = sum(i * i * fk[i] for i in range(1, k + 1))
    den = sum(i * (i - 1) * fk[i] for i in range(1, k + 1))
    est = v + fk[1] ** 2 / (2 * fk[2]) if fk[2] else v
    return [fk[1], fk[2], round(num / den, 12) if den else 0, round(est, 12), num, den]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if chao_bunge(vals) != IDENT_CB:
        errs.append("identifier chao-bunge profile drifted; update pin deliberately")
    if chao_bunge(list("".join(vals))) != CHAR_CB:
        errs.append("identifier character chao-bunge profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzcb = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
