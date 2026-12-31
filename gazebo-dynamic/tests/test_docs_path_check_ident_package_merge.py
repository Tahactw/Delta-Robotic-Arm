"""docs_path_check.py identifier package-merge vs DOCS_AUDIT.md anchors parity (#6737)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_PACKAGE_MERGE = [5.072727272727, 7, 1.0]
CHAR_PACKAGE_MERGE = [4.484288354898, 8, 1.0]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def package_merge(vals, limit=8):
    counts = Counter(vals)
    n = len(vals)
    leaves = sorted([(c, [x]) for x, c in counts.items()], key=lambda t: t[0])
    cur = leaves
    for _ in range(limit - 1):
        packaged = [
            (cur[i][0] + cur[i + 1][0], cur[i][1] + cur[i + 1][1])
            for i in range(0, len(cur) - 1, 2)
        ]
        cur = sorted(packaged + leaves, key=lambda t: t[0])
    lengths = Counter()
    for _, syms in cur[: 2 * len(counts) - 2]:
        for x in syms:
            lengths[x] += 1
    avg = sum(counts[x] * lengths[x] for x in counts) / n
    return [round(avg, 12), max(lengths.values()), round(sum(2 ** -lengths[x] for x in counts), 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if package_merge(vals) != IDENT_PACKAGE_MERGE:
        errs.append("identifier package-merge profile drifted; update pin deliberately")
    if package_merge(list("".join(vals))) != CHAR_PACKAGE_MERGE:
        errs.append("identifier character package-merge profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzpm = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
