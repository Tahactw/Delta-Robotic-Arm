"""gen_world.py identifier recurrence vs README.md anchors parity (#5298)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_RECUR = [732, 30, 97, 0.813333333333]
CHAR_RECUR = [2719, 7, 115, 0.982652692447]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def recurrence(vals):
    seen = set()
    repeats = 0
    first = None
    for i, v in enumerate(vals):
        if v in seen:
            repeats += 1
            if first is None:
                first = i
        seen.add(v)
    adj = sum(1 for a, b in zip(vals, vals[1:]) if a == b)
    return [repeats, first, adj, round(repeats / len(vals), 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if recurrence(vals) != IDENT_RECUR:
        errs.append("identifier recurrence profile drifted; update pin deliberately")
    if recurrence(list("".join(vals))) != CHAR_RECUR:
        errs.append("identifier character recurrence profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzrecur = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
