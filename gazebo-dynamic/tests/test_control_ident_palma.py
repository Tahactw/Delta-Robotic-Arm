"""control.py identifier palma vs CONTROL.md anchors parity (#4666)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_PALMA = [0.408099688474, 0.122533748702, 3.330508474576]
CHAR_PALMA = [0.367887763055, 0.014614185503, 25.173333333333]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def palma(vals):
    freq = sorted(Counter(vals).values())
    n = len(freq)
    s = sum(freq)
    top = sum(freq[-max(1, int(n * 0.1)):]) / s
    bot = sum(freq[:max(1, int(n * 0.4))]) / s
    return [round(top, 12), round(bot, 12), round(top / bot, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if palma(vals) != IDENT_PALMA:
        errs.append("identifier palma ratio drifted; update pin deliberately")
    if palma(list("".join(vals))) != CHAR_PALMA:
        errs.append("identifier character palma ratio drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzpalma = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
