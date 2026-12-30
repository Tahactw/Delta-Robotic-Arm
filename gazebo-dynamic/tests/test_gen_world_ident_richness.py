"""gen_world.py identifier richness vs README.md anchors parity (#5028)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_RICH = [0.186666666667, 5.6, 0.753258838642, 24.5501776669]
CHAR_RICH = [0.017347307553, 0.912507952052, 0.488447636146, 5.930211020864]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def richness(vals):
    n = len(vals)
    v = len(set(vals))
    return [
        round(v / n, 12),
        round(v / math.sqrt(n), 12),
        round(math.log(v) / math.log(n), 12),
        round((v - 1) / math.log(n), 12),
    ]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if richness(vals) != IDENT_RICH:
        errs.append("identifier richness profile drifted; update pin deliberately")
    if richness(list("".join(vals))) != CHAR_RICH:
        errs.append("identifier character richness profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzrich = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
