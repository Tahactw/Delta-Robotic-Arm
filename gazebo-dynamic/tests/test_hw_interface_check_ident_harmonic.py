"""Identifier-harmonic parity for hw_interface_check.py (Issue #4849, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
H=n/sum(1/f_i), G=exp(mean ln f_i), mu=N/n, median type-7 Q(0.5),
Q=sqrt(mean f_i^2), C=sum(f_i^2)/sum(f_i), population std; ratios
H/mu,G/mu,median/mu,Q/mu,C/mu,H/G,G/median (0.0 if denominator 0),
floats rounded 12dp. Bands f<H, H<=f<G, G<=f<mu, mu<=f<Q, f>=Q use
exact comparisons before rounding; empty if n==0.
Code-only divergence pinned: no identifier-harmonic anchors in repo Markdown.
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
    if not fs:
        return 0.0
    h = (len(fs) - 1) * 0.5
    lo, hi = math.floor(h), math.ceil(h)
    return fs[lo] + (h - lo) * (fs[hi] - fs[lo])


def _profile(freq):
    total = sum(freq.values())
    n = len(freq)
    r = lambda x: round(x, 12)
    if n == 0:
        return (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, [0.0] * 7,
                [[] for _ in range(5)], [0] * 5, [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    var = sum((f - mu) ** 2 for f in fs) / n
    s = math.sqrt(var)
    harm = n / sum(1 / f for f in fs)
    geo = math.exp(sum(math.log(f) for f in fs) / n)
    quad = math.sqrt(sum(f * f for f in fs) / n)
    contra = sum(f * f for f in fs) / total if total else 0.0
    ratio = lambda a, b: r(a / b) if b else 0.0
    ratios = [ratio(harm, mu), ratio(geo, mu), ratio(med, mu),
              ratio(quad, mu), ratio(contra, mu), ratio(harm, geo),
              ratio(geo, med)]
    bands = [sorted(x for x, f in freq.items() if f < harm),
             sorted(x for x, f in freq.items() if harm <= f < geo),
             sorted(x for x, f in freq.items() if geo <= f < mu),
             sorted(x for x, f in freq.items() if mu <= f < quad),
             sorted(x for x, f in freq.items() if f >= quad)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return (r(harm), r(geo), r(mu), r(med), r(quad), r(contra), r(s),
            ratios, bands, [len(b) for b in bands], top)


class TestHwInterfaceCheckIdentHarmonic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.harmonic, cls.geometric, cls.mean, cls.median, cls.quadratic,
         cls.contraharmonic, cls.pop_std, cls.ratios, cls.bands,
         cls.band_counts, cls.top_shares) = _profile(cls.freq)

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

    def test_means_median_std_ratios_top_shares(self):
        self.assertEqual(self.harmonic, 1.98479498595)
        self.assertEqual(self.geometric, 2.53071041723)
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(self.median, 2.0)
        self.assertEqual(self.quadratic, 4.543574341486)
        self.assertEqual(self.contraharmonic, 6.09)
        self.assertEqual(self.pop_std, 3.025411859636)
        self.assertEqual(self.ratios, [0.585514520855, 0.746559573083, 0.59, 1.340354430738, 1.79655, 0.784283722245, 1.265355208615])
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])

    def test_bands_top_bottom_fof(self):
        self.assertEqual(self.bands, [['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'], ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'], ['__file__', 'cols', 'freeze', 'isinstance', 'items', 'json', 'missing', 'resolve', 'sys'], ['Path', 'args', 'argv', 'good', 'i', 'print', 'suction', 'walk', 'x'], ['append', 'check', 'contract', 'errors', 'get', 'key', 'limits', 'parent', 'path', 'v', 'want']])
        self.assertEqual(self.band_counts, [16, 14, 9, 9, 11])
        self.assertEqual(self.ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('count', 1), ('dict', 1), ('dumps', 1), ('ensure_ascii', 1), ('enumerate', 1), ('exit', 1), ('file', 1), ('float', 1), ('isfinite', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})

    def test_no_documented_identifier_harmonic_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-harmonic" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
