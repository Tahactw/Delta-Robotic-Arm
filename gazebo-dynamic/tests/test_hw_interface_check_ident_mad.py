"""Identifier-mad parity for hw_interface_check.py (Issue #4789, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
Median/MAD type-7 Q(0.5); scaled MAD 1.4826*MAD; mean absolute deviations
about median/mean; population std; ratios per Issue formulas/edge cases
(n==0, med==0, s==0, scaled MAD==0 beyond rule).
Code-only divergence pinned: no identifier-mad anchors in repo Markdown.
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


def _q50(fs):
    n = len(fs)
    h = (n - 1) * 0.5
    lo, hi = math.floor(h), math.ceil(h)
    return fs[lo] + (h - lo) * (fs[hi] - fs[lo])


def _profile(freq):
    total = sum(freq.values())
    n = len(freq)
    if n == 0:
        return (0.0,) * 10 + (0, 0, 0, [], [], 0, 0, 0, [], [0.0] * 3)
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    dev = {k: abs(v - med) for k, v in freq.items()}
    mad = _q50(sorted(dev.values()))
    scaled = 1.4826 * mad
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    below = sorted(k for k, v in freq.items() if v < med)
    equal = sum(1 for v in freq.values() if v == med)
    above = sorted(k for k, v in freq.items() if v > med)
    if scaled == 0:
        beyond = sorted(k for k, d in dev.items() if d > 0)
    else:
        beyond = sorted(k for k, d in dev.items() if d > 3 * scaled)
    desc = sorted(fs, reverse=True)
    top = [round(sum(desc[:min(k, n)]) / total, 12) for k in (1, 5, 10)]
    return (
        round(mu, 12), round(med, 12), round(mad, 12), round(scaled, 12),
        round(sum(dev.values()) / n, 12),
        round(sum(abs(f - mu) for f in fs) / n, 12), round(s, 12),
        round(mad / med, 12) if med else 0.0,
        round(scaled / med, 12) if med else 0.0,
        round(scaled / s, 12) if s else 0.0,
        len(below), equal, len(above), below, above,
        sum(1 for d in dev.values() if d <= mad),
        sum(1 for d in dev.values() if d <= scaled),
        len(beyond), beyond, top)


class TestHwInterfaceCheckIdentMad(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.mean, cls.median, cls.mad, cls.scaled_mad,
         cls.mean_abs_dev_median, cls.mean_abs_dev_mean, cls.pop_std,
         cls.mad_med_ratio, cls.scaled_mad_med_ratio,
         cls.scaled_mad_std_ratio, cls.below, cls.equal, cls.above,
         cls.below_ids, cls.above_ids, cls.within_mad, cls.within_scaled,
         cls.beyond, cls.beyond_ids, cls.top_shares) = _profile(cls.freq)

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

    def test_mad_profile(self):
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(self.median, 2.0)
        self.assertEqual(self.mad, 1.0)
        self.assertEqual(self.scaled_mad, 1.4826)
        self.assertEqual(self.mean_abs_dev_median, 1.932203389831)
        self.assertEqual(self.mean_abs_dev_mean, 2.074691180695)
        self.assertEqual(self.pop_std, 3.025411859636)
        self.assertEqual(self.mad_med_ratio, 0.5)
        self.assertEqual(self.scaled_mad_med_ratio, 0.7413)
        self.assertEqual(self.scaled_mad_std_ratio, 0.490048981357)

    def test_median_split_within_beyond_top_bottom_fof(self):
        self.assertEqual(self.below, 16)
        self.assertEqual(self.equal, 14)
        self.assertEqual(self.above, 29)
        self.assertEqual(self.below_ids, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.above_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.within_mad, 39)
        self.assertEqual(self.within_scaled, 39)
        self.assertEqual(self.beyond, 7)
        self.assertEqual(self.beyond_ids, ['append', 'errors', 'get', 'key', 'limits', 'path', 'v'])
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])
        self.assertEqual(self.ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('count', 1), ('dict', 1), ('dumps', 1), ('ensure_ascii', 1), ('enumerate', 1), ('exit', 1), ('file', 1), ('float', 1), ('isfinite', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})

    def test_no_documented_identifier_mad_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-mad" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
