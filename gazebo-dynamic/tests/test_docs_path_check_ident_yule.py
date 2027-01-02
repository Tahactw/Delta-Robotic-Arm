"""docs_path_check.py identifier yule vs DOCS_AUDIT.md anchors parity (#5357)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_YULE = [289.256198347107, 0.003457142857, 460]
CHAR_YULE = [568.468742419221, 0.001759111672, 17179]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def yule(vals):
    n = len(vals)
    s2 = sum(f * f for f in Counter(vals).values())
    k = 10000 * (s2 - n) / (n * n)
    return [round(k, 12), round(1 / k, 12), s2]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if yule(vals) != IDENT_YULE:
        errs.append("identifier yule profile drifted; update pin deliberately")
    if yule(list("".join(vals))) != CHAR_YULE:
        errs.append("identifier character yule profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzyule = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
