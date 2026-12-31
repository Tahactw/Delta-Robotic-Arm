"""docs_path_check.py identifier mtld vs DOCS_AUDIT.md anchors parity (#5387)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_MTLD = [18.666666666667, 11.677074041035, 15.171870353851]
CHAR_MTLD = [11.105571847507, 11.760869565217, 11.433220706362]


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
        self.assertTrue(errors(self.s + "\nzzmtld = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
