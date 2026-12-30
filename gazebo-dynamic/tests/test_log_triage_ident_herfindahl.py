"""Identifier-herfindahl parity for log_triage.py (Issue #4551, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
HHI=sum(p_i^2), p_i=f_i/N; effective=1/HHI; Simpson=1-HHI;
normalized=(HHI-1/n)/(1-1/n); edge cases per Issue.
Code-only divergence pinned: no identifier-herfindahl anchors in repo Markdown.
"""
import ast
import collections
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


def _herfindahl(freq):
    total = sum(freq.values())
    n = len(freq)
    if total == 0:
        return 0.0, 0.0, 0.0, 0.0
    hhi = sum((f / total) ** 2 for f in freq.values())
    effective = 1 / hhi if hhi else 0.0
    simpson = 1 - hhi
    normalized = 1.0 if n <= 1 else (hhi - 1 / n) / (1 - 1 / n)
    return hhi, effective, simpson, normalized


class TestLogTriageIdentHerfindahl(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.hhi, cls.effective, cls.simpson, cls.normalized = _herfindahl(cls.freq)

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

    def test_mean_median_and_herfindahl(self):
        self.assertEqual(round(len(self.ids) / len(self.distinct), 12), 5.135265700483)
        self.assertEqual(statistics.median(sorted(self.freq.values())), 3)
        self.assertEqual(round(self.hhi, 12), 0.010148066009)
        self.assertEqual(round(self.effective, 12), 98.540943577222)
        self.assertEqual(round(self.simpson, 12), 0.989851933991)
        self.assertEqual(round(self.normalized, 12), 0.005342959533)

    def test_top_shares_top10_and_frequency_of_frequencies(self):
        total = len(self.ids)
        for k, expected in [(1, 0.032925682032), (5, 0.13640639699), (10, 0.222953904045)]:
            self.assertEqual(round(sum(f for _, f in self.ranked[:k]) / total, 12), expected)
        top10 = [(ident, f, round(f / total, 12)) for ident, f in self.ranked[:10]]
        self.assertEqual(top10, [('r', 35, 0.032925682032), ('triage', 31, 0.029162746943), ('int', 29, 0.027281279398), ('str', 26, 0.024459078081), ('thresholds', 24, 0.022577610536), ('anomalies', 22, 0.020696142992), ('float', 20, 0.018814675447), ('path', 19, 0.017873941675), ('DataError', 16, 0.015051740357), ('append', 15, 0.014111006585)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 38, 2: 40, 3: 27, 4: 23, 5: 17, 6: 8, 7: 18, 8: 5, 9: 7, 10: 3, 11: 1, 12: 3, 13: 2, 14: 5, 15: 1, 16: 1, 19: 1, 20: 1, 22: 1, 24: 1, 26: 1, 29: 1, 31: 1, 35: 1})

    def test_no_documented_identifier_herfindahl_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-herfindahl" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
