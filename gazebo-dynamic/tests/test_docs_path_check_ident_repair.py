"""docs_path_check.py identifier repair vs DOCS_AUDIT.md anchors parity (#6587)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_REPAIR = [3, 104, 1.0]
CHAR_REPAIR = [92, 156, 0.628465804067]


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
        self.assertTrue(errors(self.s + "\nzzrepair = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
