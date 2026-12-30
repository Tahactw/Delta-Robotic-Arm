"""Identifier-atkinson parity for log_triage.py (Issue #4611, static, no sim).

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
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "log_triage.py"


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


class TestLogTriageIdentAtkinson(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        (cls.mean, cls.geometric_mean, cls.ede, cls.atkinson,
         cls.welfare, cls.top_shares) = _atkinson(cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.ids), 1063)
        self.assertEqual(len(self.distinct), 207)

    def test_minimum_and_maximum(self):
        maxf = max(self.freq.values())
        minf = min(self.freq.values())
        self.assertEqual(maxf, 35)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == maxf), ['r'])
        self.assertEqual(minf, 1)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == minf), ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])

    def test_mean_median_geometric_mean_and_ede(self):
        self.assertEqual(self.mean, 5.135265700483)
        self.assertEqual(statistics.median(sorted(self.freq.values())), 3)
        self.assertEqual(self.geometric_mean, 3.480443470436)
        self.assertEqual(self.ede, [4.217075363133, 3.480443470436, 2.492110392874])

    def test_atkinson_welfare_top_shares_top10_and_fof(self):
        self.assertEqual(self.atkinson, [0.178800940575, 0.322246661919, 0.514706630927])
        self.assertEqual(self.welfare, [0.821199059425, 0.677753338081, 0.485293369073])
        self.assertEqual(self.top_shares, [0.032925682032, 0.13640639699, 0.222953904045])
        self.assertEqual(self.ranked[:10], [('r', 35), ('triage', 31), ('int', 29), ('str', 26), ('thresholds', 24), ('anomalies', 22), ('float', 20), ('path', 19), ('DataError', 16), ('append', 15)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 38, 2: 40, 3: 27, 4: 23, 5: 17, 6: 8, 7: 18, 8: 5, 9: 7, 10: 3, 11: 1, 12: 3, 13: 2, 14: 5, 15: 1, 16: 1, 19: 1, 20: 1, 22: 1, 24: 1, 26: 1, 29: 1, 31: 1, 35: 1})

    def test_no_documented_identifier_atkinson_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-atkinson" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
