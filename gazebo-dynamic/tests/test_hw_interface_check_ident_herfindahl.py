"""Identifier-herfindahl parity for hw_interface_check.py (Issue #4549, static, no sim).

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


class TestHwInterfaceCheckIdentHerfindahl(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.hhi, cls.effective, cls.simpson, cls.normalized = _herfindahl(cls.freq)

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

    def test_mean_median_and_herfindahl(self):
        self.assertEqual(round(len(self.ids) / len(self.distinct), 12), 3.389830508475)
        self.assertEqual(statistics.median(sorted(self.freq.values())), 2)
        self.assertEqual(round(self.hhi, 12), 0.03045)
        self.assertEqual(round(self.effective, 12), 32.840722495895)
        self.assertEqual(round(self.simpson, 12), 0.96955)
        self.assertEqual(round(self.normalized, 12), 0.01373362069)

    def test_top_shares_top10_and_frequency_of_frequencies(self):
        total = len(self.ids)
        for k, expected in [(1, 0.08), (5, 0.28), (10, 0.44)]:
            self.assertEqual(round(sum(f for _, f in self.ranked[:k]) / total, 12), expected)
        top10 = [(ident, f, round(f / total, 12)) for ident, f in self.ranked[:10]]
        self.assertEqual(top10, [('get', 16, 0.08), ('errors', 15, 0.075), ('append', 9, 0.045), ('key', 8, 0.04), ('path', 8, 0.04), ('limits', 7, 0.035), ('v', 7, 0.035), ('contract', 6, 0.03), ('parent', 6, 0.03), ('want', 6, 0.03)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})

    def test_no_documented_identifier_herfindahl_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-herfindahl" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
