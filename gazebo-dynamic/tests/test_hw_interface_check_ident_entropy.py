"""Identifier-entropy parity for hw_interface_check.py (Issue #4459, static, no sim).

Target is read as text and parsed with ast only; never imported/executed.
Identifiers collected from Name.id, arg.arg, FunctionDef/AsyncFunctionDef/
ClassDef.name, Attribute.attr, keyword.arg (skip None), distinct
case-sensitively. For distinct identifier frequency f and total N,
p = f/N; Shannon entropy H = -sum(p * log2(p)) bits; effective
vocabulary = 2**H; normalized entropy = H / log2(distinct).
Code-only divergence pinned: no identifier-entropy anchors in repo Markdown.
"""
import ast
import collections
import math
import pathlib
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


class TestHwInterfaceCheckIdentEntropy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.ids), 200)
        self.assertEqual(len(self.distinct), 59)

    def test_minimum_and_maximum(self):
        maxf = max(self.freq.values())
        minf = min(self.freq.values())
        self.assertEqual(maxf, 16)
        self.assertEqual(
            sorted(s for s in self.distinct if self.freq[s] == maxf),
            ['get'],
        )
        self.assertEqual(minf, 1)
        self.assertEqual(
            sorted(s for s in self.distinct if self.freq[s] == minf),
            ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'],
        )

    def test_entropy_values(self):
        total = len(self.ids)
        entropy = -sum(
            (f / total) * math.log2(f / total) for f in self.freq.values()
        )
        effective = 2 ** entropy
        normalized = (
            entropy / math.log2(len(self.distinct))
            if len(self.distinct) > 1
            else 0.0
        )
        self.assertEqual(round(entropy, 12), 5.447013160461)
        self.assertEqual(round(effective, 12), 43.622881365092)
        self.assertEqual(round(normalized, 12), 0.925946571083)

    def test_top10_and_frequency_of_frequencies(self):
        self.assertEqual(
            sorted(self.freq.items(), key=lambda kv: (-kv[1], kv[0]))[:10],
            [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)],
        )
        self.assertEqual(
            dict(sorted(collections.Counter(self.freq.values()).items())),
            {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1},
        )

    def test_no_documented_identifier_entropy_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-entropy" in md.read_text(
                encoding="utf-8", errors="ignore"
            ):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
