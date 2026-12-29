"""control.py identifier mtld vs CONTROL.md anchors parity (#5386)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_MTLD = [12.217063989962, 11.940579710145, 12.078821850054]
CHAR_MTLD = [10.627616300569, 10.537987679671, 10.58280199012]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def mtld(vals):
    def one(seq):
        factors = 0
        types = set()
        tokens = 0
        for v in seq:
            types.add(v)
            tokens += 1
            if len(types) / tokens <= 0.72:
                factors += 1
                types = set()
                tokens = 0
        if tokens:
            ttr = len(types) / tokens
            factors += (1 - ttr) / (1 - 0.72) if ttr < 1 else 0
        return len(seq) / factors if factors else float(len(seq))

    fwd = one(vals)
    rev = one(vals[::-1])
    return [round(fwd, 12), round(rev, 12), round((fwd + rev) / 2, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if mtld(vals) != IDENT_MTLD:
        errs.append("identifier mtld profile drifted; update pin deliberately")
    if mtld(list("".join(vals))) != CHAR_MTLD:
        errs.append("identifier character mtld profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzmtld = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
