"""docs_path_check.py identifier lorenz vs DOCS_AUDIT.md anchors parity (#4580)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_LORENZ = [0.090909090909, 0.254545454545, 0.463636363636, 0.672727272727]
CHAR_LORENZ = [0.029574861368, 0.109057301294, 0.354898336414, 0.632162661738]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def lorenz(vals):
    freq = sorted(Counter(vals).values())
    n = len(freq)
    s = sum(freq)
    return [round(sum(freq[:max(1, int(n * q))]) / s, 12) for q in (0.25, 0.5, 0.75, 0.9)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if lorenz(vals) != IDENT_LORENZ:
        errs.append("identifier lorenz shares drifted; update pin deliberately")
    if lorenz(list("".join(vals))) != CHAR_LORENZ:
        errs.append("identifier character lorenz shares drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzlorenz = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
