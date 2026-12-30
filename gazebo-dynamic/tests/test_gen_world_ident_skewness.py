"""gen_world.py identifier skewness vs README.md anchors parity (#4728)."""
import ast
import math
import statistics
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_SKEW = [3.13315748032, 3.161455058863, 1.075811598905]
CHAR_SKEW = [1.111670782596, 1.147857318322, 1.698771559453]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def skewness(vals):
    x = list(Counter(vals).values())
    n = len(x)
    mu = sum(x) / n
    m2 = sum((v - mu) ** 2 for v in x) / n
    m3 = sum((v - mu) ** 3 for v in x) / n
    g1 = m3 / m2 ** 1.5
    adj = g1 * math.sqrt(n * (n - 1)) / (n - 2)
    pearson = 3 * (mu - statistics.median(x)) / math.sqrt(m2)
    return [round(g1, 12), round(adj, 12), round(pearson, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if skewness(vals) != IDENT_SKEW:
        errs.append("identifier skewness profile drifted; update pin deliberately")
    if skewness(list("".join(vals))) != CHAR_SKEW:
        errs.append("identifier character skewness profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzskew = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
