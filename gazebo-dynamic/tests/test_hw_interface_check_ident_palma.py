"""Identifier-palma parity for hw_interface_check.py (Issue #4669, static, no sim).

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


class TestHwInterfaceCheckIdentPalma(unittest.TestCase):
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
        self.assertEqual(len(self.ids), 200)
        self.assertEqual(len(self.distinct), 59)

    def test_minimum_and_maximum(self):
        maxf = max(self.freq.values())
        minf = min(self.freq.values())
        self.assertEqual(maxf, 16)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == maxf), ['get'])
        self.assertEqual(minf, 1)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == minf), ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])

    def test_mean_median_and_palma(self):
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(statistics.median(sorted(self.freq.values())), 2)
        self.assertEqual(self.k_top, 5)
        self.assertEqual(self.k_bottom, 23)
        self.assertEqual(self.s_top, 0.28)
        self.assertEqual(self.s_bottom, 0.15)
        self.assertEqual(self.palma, 1.866666666667)

    def test_hoover_top_bottom_and_fof(self):
        self.assertEqual(self.hoover, 0.306016949153)
        self.assertEqual(self.hoover_n, 61.203389830508)
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])
        self.assertEqual(self.ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('count', 1), ('dict', 1), ('dumps', 1), ('ensure_ascii', 1), ('enumerate', 1), ('exit', 1), ('file', 1), ('float', 1), ('isfinite', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})

    def test_no_documented_identifier_palma_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-palma" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
