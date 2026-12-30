"""docs_path_check.py identifier burstiness vs DOCS_AUDIT.md anchors parity (#5207)."""
import ast
import statistics
import unittest
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_BURST = [68, 21.220588235294, 21.016691957357, -0.004827400747, 85]
CHAR_BURST = [506, 28.581027667984, 54.038874491019, 0.308132134725, 412]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def burstiness(vals):
    pos = defaultdict(list)
    for i, v in enumerate(vals):
        pos[v].append(i)
    gaps = [b - a for ps in pos.values() for a, b in zip(ps, ps[1:])]
    m = sum(gaps) / len(gaps)
    sd = statistics.pstdev(gaps)
    return [len(gaps), round(m, 12), round(sd, 12), round((sd - m) / (sd + m), 12), max(gaps)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if burstiness(vals) != IDENT_BURST:
        errs.append("identifier burstiness profile drifted; update pin deliberately")
    if burstiness(list("".join(vals))) != CHAR_BURST:
        errs.append("identifier character burstiness profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzburst = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
