"""control.py identifier tsallis vs CONTROL.md anchors parity (#5146)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_TS = [21.705986709781, 1.729431002646, 0.967519940822, 0.497910967761]
CHAR_TS = [8.430449475664, 1.529047188979, 0.938952723698, 0.497588232369]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def tsallis(vals):
    c = Counter(vals)
    n = len(vals)
    p = [x / n for x in c.values()]
    return [round((1 - sum(q ** qq for q in p)) / (qq - 1), 12) for qq in (0.5, 1.5, 2, 3)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if tsallis(vals) != IDENT_TS:
        errs.append("identifier tsallis profile drifted; update pin deliberately")
    if tsallis(list("".join(vals))) != CHAR_TS:
        errs.append("identifier character tsallis profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzts = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
