"""docs_path_check.py identifier mad vs DOCS_AUDIT.md anchors parity (#4787)."""
import ast
import statistics
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_MAD = [2.0, 1.0, 1.4826, 1.492063492063]
CHAR_MAD = [10, 8, 11.8608, 12.803265306122]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def mad(vals):
    x = list(Counter(vals).values())
    med = statistics.median(x)
    m = statistics.median([abs(v - med) for v in x])
    mean_ad = sum(abs(v - sum(x) / len(x)) for v in x) / len(x)
    return [round(med, 12), round(m, 12), round(1.4826 * m, 12), round(mean_ad, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if mad(vals) != IDENT_MAD:
        errs.append("identifier mad profile drifted; update pin deliberately")
    if mad(list("".join(vals))) != CHAR_MAD:
        errs.append("identifier character mad profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzmad = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
