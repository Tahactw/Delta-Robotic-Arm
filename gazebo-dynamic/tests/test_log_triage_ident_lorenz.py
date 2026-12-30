"""Identifier-lorenz parity for log_triage.py (Issue #4584, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
Frequencies sorted ascending; Lorenz L(k/n)=sum smallest k / N;
decile k_d=floor(d*n/10); edge cases per Issue.
Code-only divergence pinned: no identifier-lorenz anchors in repo Markdown.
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


def _lorenz(freq):
    total = sum(freq.values())
    n = len(freq)
    if total == 0 or n == 0:
        return [0.0] * 9, 0.0, 0.0, 0.0, 0.0, [(0.0, 0.0)]
    xs = sorted(freq.values())
    cum = [0]
    for x in xs:
        cum.append(cum[-1] + x)

    def share_k(k):
        return round(cum[k] / total, 12)

    deciles = [share_k(math.floor(d * n / 10)) for d in range(1, 10)]
    points = [(round(k / n, 12), share_k(k)) for k in
              [0, math.floor(n / 4), math.floor(n / 2), math.floor(3 * n / 4), n]]
    return (deciles, share_k(math.floor(n / 2)), share_k(math.floor(n / 4)),
            round(1 - deciles[8], 12),
            round(1 - share_k(math.floor(3 * n / 4)), 12), points)


class TestLogTriageIdentLorenz(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        (cls.deciles, cls.bottom_half, cls.bottom_quartile, cls.top_decile,
         cls.top_quartile, cls.points) = _lorenz(cls.freq)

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

    def test_mean_median_and_decile_shares(self):
        self.assertEqual(round(len(self.ids) / len(self.distinct), 12), 5.135265700483)
        self.assertEqual(statistics.median(sorted(self.freq.values())), 3)
        self.assertEqual(self.deciles, [0.018814675447, 0.041392285983, 0.080903104421, 0.122295390405, 0.181561618062, 0.258701787394, 0.349012229539, 0.47789275635, 0.64252116651])

    def test_half_quartile_top_shares_points_top10_and_fof(self):
        self.assertEqual(self.bottom_half, 0.181561618062)
        self.assertEqual(self.bottom_quartile, 0.06020696143)
        self.assertEqual(self.top_decile, 0.35747883349)
        self.assertEqual(self.top_quartile, 0.587958607714)
        self.assertEqual(self.points, [(0.0, 0.0), (0.246376811594, 0.06020696143), (0.497584541063, 0.181561618062), (0.748792270531, 0.412041392286), (1.0, 1.0)])
        self.assertEqual(self.ranked[:10], [('r', 35), ('triage', 31), ('int', 29), ('str', 26), ('thresholds', 24), ('anomalies', 22), ('float', 20), ('path', 19), ('DataError', 16), ('append', 15)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 38, 2: 40, 3: 27, 4: 23, 5: 17, 6: 8, 7: 18, 8: 5, 9: 7, 10: 3, 11: 1, 12: 3, 13: 2, 14: 5, 15: 1, 16: 1, 19: 1, 20: 1, 22: 1, 24: 1, 26: 1, 29: 1, 31: 1, 35: 1})

    def test_no_documented_identifier_lorenz_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-lorenz" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
