"""control.py identifier repair vs CONTROL.md anchors parity (#6586)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_REPAIR = [94, 682, 0.903426791277]
CHAR_REPAIR = [510, 856, 0.365549493375]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def repair(vals):
    seq = list(vals)
    rules = 0
    nid = 0
    while True:
        pairs = Counter(zip(seq, seq[1:]))
        if not pairs:
            break
        (a, b), c = pairs.most_common(1)[0]
        if c < 2:
            break
        new = ("R", nid)
        nid += 1
        rules += 1
        out = []
        i = 0
        while i < len(seq):
            if i + 1 < len(seq) and seq[i] == a and seq[i + 1] == b:
                out.append(new)
                i += 2
            else:
                out.append(seq[i])
                i += 1
        seq = out
    n = len(vals)
    return [rules, len(seq), round((len(seq) + 2 * rules) / n, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if repair(vals) != IDENT_REPAIR:
        errs.append("identifier repair profile drifted; update pin deliberately")
    if repair(list("".join(vals))) != CHAR_REPAIR:
        errs.append("identifier character repair profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzrepair = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
