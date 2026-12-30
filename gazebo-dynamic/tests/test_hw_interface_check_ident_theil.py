"""Identifier-theil parity for hw_interface_check.py (Issue #4639, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
Theil T (GE(1)) = sum p_i ln(f_i/mu); Theil L (GE(0)) = (1/n) sum ln(mu/f_i);
GE(2) = (1/(2n)) sum((f_i/mu)^2 - 1) = 0.5 CV^2; exp(-L), exp(T) pinned;
edge cases (N==0 or n==0 -> all zero) per Issue.
Code-only divergence pinned: no identifier-theil anchors in repo Markdown.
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


def _theil(freq):
    total = sum(freq.values())
    n = len(freq)
    if total == 0 or n == 0:
        return (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, [0.0] * 3)
    mu = total / n
    fs = list(freq.values())
    sd = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    cv = sd / mu
    theil_t = sum((f / total) * math.log(f / mu) for f in fs)
    theil_l = (1 / n) * sum(math.log(mu / f) for f in fs)
    ge2 = (1 / (2 * n)) * sum((f / mu) ** 2 - 1 for f in fs)
    desc = sorted(fs, reverse=True)
    top = [round(sum(desc[:min(k, n)]) / total, 12) for k in (1, 5, 10)]
    return (round(mu, 12), round(sd, 12), round(cv, 12),
            round(theil_t, 12), round(theil_l, 12), round(ge2, 12),
            round(math.exp(-theil_l), 12), round(math.exp(theil_t), 12), top)


class TestHwInterfaceCheckIdentTheil(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        (cls.mean, cls.pop_std, cls.cv, cls.theil_t, cls.theil_l,
         cls.ge2, cls.exp_neg_l, cls.exp_t, cls.top_shares) = _theil(cls.freq)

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

    def test_mean_median_std_cv_and_theil(self):
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(statistics.median(sorted(self.freq.values())), 2)
        self.assertEqual(self.pop_std, 3.025411859636)
        self.assertEqual(self.cv, 0.892496498593)
        self.assertEqual(self.theil_t, 0.301955629259)
        self.assertEqual(self.theil_l, 0.292279861995)

    def test_ge2_exp_top_shares_top10_and_fof(self):
        self.assertEqual(self.ge2, 0.398275)
        self.assertEqual(self.exp_neg_l, 0.746559573083)
        self.assertEqual(self.exp_t, 1.352501213898)
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])
        self.assertEqual(self.ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})

    def test_no_documented_identifier_theil_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-theil" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
