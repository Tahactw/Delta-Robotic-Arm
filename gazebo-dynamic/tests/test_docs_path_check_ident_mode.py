"""docs_path_check.py identifier mode vs DOCS_AUDIT.md anchors parity (#4967)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_MODE = [[('tok', 10), ('doc', 8), ('rel', 7), ('argv', 6), ('Path', 5)], [1, 2], 14]
CHAR_MODE = [[('t', 57), ('o', 50), ('e', 46), ('r', 46), ('a', 40)], [2], 8]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def mode_profile(vals):
    c = Counter(vals)
    top = sorted(c.items(), key=lambda kv: (-kv[1], kv[0]))[:5]
    freq = Counter(c.values())
    mf = max(freq.values())
    return [top, sorted(k for k, v in freq.items() if v == mf), mf]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if mode_profile(vals) != IDENT_MODE:
        errs.append("identifier mode profile drifted; update pin deliberately")
    if mode_profile(list("".join(vals))) != CHAR_MODE:
        errs.append("identifier character mode profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzmode = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
