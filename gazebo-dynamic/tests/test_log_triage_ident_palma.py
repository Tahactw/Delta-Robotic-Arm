"""Identifier-palma parity for log_triage.py (Issue #4671, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
Palma: k_top=max(1,floor(0.10n)) largest, k_bottom=max(1,floor(0.40n))
smallest distinct identifiers; S_top/S_bottom shares of N; P=S_top/S_bottom.
Hoover H=0.5*sum|p_i-1/n| and H*N pinned; edge cases per Issue.
Code-only divergence pinned: no identifier-palma anchors in repo Markdown.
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


def _palma(freq):
    total = sum(freq.values())
    n = len(freq)
    if total == 0 or n == 0:
        return (0.0, 0, 0, 0.0, 0.0, 0.0, 0.0, 0.0, [0.0] * 3)
    mu = total / n
    fs = sorted(freq.values())
    k_top = max(1, math.floor(0.10 * n))
    k_bottom = max(1, math.floor(0.40 * n))
    s_top = sum(fs[-k_top:]) / total
    s_bottom = sum(fs[:k_bottom]) / total
    palma = s_top / s_bottom if s_bottom else 0.0
    hoover = 0.5 * sum(abs(f / total - 1 / n) for f in fs)
    desc = sorted(fs, reverse=True)
    top = [round(sum(desc[:min(k, n)]) / total, 12) for k in (1, 5, 10)]
    return (round(mu, 12), k_top, k_bottom, round(s_top, 12),
            round(s_bottom, 12), round(palma, 12), round(hoover, 12),
            round(hoover * total, 12), top)


class TestLogTriageIdentPalma(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.mean, cls.k_top, cls.k_bottom, cls.s_top, cls.s_bottom,
         cls.palma, cls.hoover, cls.hoover_n, cls.top_shares) = _palma(cls.freq)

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

    def test_mean_median_and_palma(self):
        self.assertEqual(self.mean, 5.135265700483)
        self.assertEqual(statistics.median(sorted(self.freq.values())), 3)
        self.assertEqual(self.k_top, 20)
        self.assertEqual(self.k_bottom, 82)
        self.assertEqual(self.s_top, 0.347130761994)
        self.assertEqual(self.s_bottom, 0.122295390405)
        self.assertEqual(self.palma, 2.838461538462)

    def test_hoover_top_bottom_and_fof(self):
        self.assertEqual(self.hoover, 0.346767193387)
        self.assertEqual(self.hoover_n, 368.613526570048)
        self.assertEqual(self.top_shares, [0.032925682032, 0.13640639699, 0.222953904045])
        self.assertEqual(self.ranked[:10], [('r', 35), ('triage', 31), ('int', 29), ('str', 26), ('thresholds', 24), ('anomalies', 22), ('float', 20), ('path', 19), ('DataError', 16), ('append', 15)])
        self.assertEqual(self.bottom[:10], [('ArgumentParser', 1), ('DictReader', 1), ('Error', 1), ('Exception', 1), ('JSONDecodeError', 1), ('TemporaryDirectory', 1), ('TypeError', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 38, 2: 40, 3: 27, 4: 23, 5: 17, 6: 8, 7: 18, 8: 5, 9: 7, 10: 3, 11: 1, 12: 3, 13: 2, 14: 5, 15: 1, 16: 1, 19: 1, 20: 1, 22: 1, 24: 1, 26: 1, 29: 1, 31: 1, 35: 1})

    def test_no_documented_identifier_palma_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-palma" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
