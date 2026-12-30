"""Identifier-atkinson parity for hw_interface_check.py (Issue #4609, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
Atkinson eps in {0.5, 1, 2}: EDE(eps)=((1/n)*sum f_i^(1-eps))^(1/(1-eps))
for eps != 1; EDE(1)=geometric mean; A=1-EDE/mu; W=EDE/mu; edge cases per Issue.
Code-only divergence pinned: no identifier-atkinson anchors in repo Markdown.
"""
import ast
import collections
import math
import pathlib
import statistics
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "hw_interface_check.py"


def _identifiers():
    tree = ast.parse(TARGET.read_text(encoding="utf-8"))
    out = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Name):
            out.append(node.id)
        elif isinstance(node, ast.arg):
            out.append(node.arg)
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            out.append(node.name)
        elif isinstance(node, ast.Attribute):
            out.append(node.attr)
        elif isinstance(node, ast.keyword) and node.arg is not None:
            out.append(node.arg)
    return out


def _atkinson(freq):
    total = sum(freq.values())
    n = len(freq)
    if total == 0 or n == 0:
        return 0.0, 0.0, [0.0] * 3, [0.0] * 3, [0.0] * 3, [0.0] * 3
    mu = total / n
    fs = list(freq.values())
    ede05 = ((1 / n) * sum(f ** 0.5 for f in fs)) ** (1 / 0.5)
    geo = math.exp((1 / n) * sum(math.log(f) for f in fs))
    ede2 = ((1 / n) * sum(f ** (-1) for f in fs)) ** (-1)
    ede = [round(ede05, 12), round(geo, 12), round(ede2, 12)]
    atkinson = [round(1 - e / mu, 12) for e in (ede05, geo, ede2)]
    welfare = [round(e / mu, 12) for e in (ede05, geo, ede2)]
    desc = sorted(fs, reverse=True)
    top = [round(sum(desc[:min(k, n)]) / total, 12) for k in (1, 5, 10)]
    return round(mu, 12), round(geo, 12), ede, atkinson, welfare, top


class TestHwInterfaceCheckIdentAtkinson(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        (cls.mean, cls.geometric_mean, cls.ede, cls.atkinson,
         cls.welfare, cls.top_shares) = _atkinson(cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.ids), 200)
        self.assertEqual(len(self.distinct), 59)

    def test_minimum_and_maximum(self):
        maxf = max(self.freq.values())
        minf = min(self.freq.values())
        self.assertEqual(maxf, 16)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == maxf), ['get'])
        self.assertEqual(minf, 1)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == minf), ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])

    def test_mean_median_geometric_mean_and_ede(self):
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(statistics.median(sorted(self.freq.values())), 2)
        self.assertEqual(self.geometric_mean, 2.53071041723)
        self.assertEqual(self.ede, [2.918498786805, 2.53071041723, 1.98479498595])

    def test_atkinson_welfare_top_shares_top10_and_fof(self):
        self.assertEqual(self.atkinson, [0.139042857892, 0.253440426917, 0.414485479145])
        self.assertEqual(self.welfare, [0.860957142108, 0.746559573083, 0.585514520855])
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])
        self.assertEqual(self.ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})

    def test_no_documented_identifier_atkinson_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-atkinson" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
