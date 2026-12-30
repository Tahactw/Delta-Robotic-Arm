"""Identifier-power-mean parity for hw_interface_check.py (Issue #4879, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
mu=N/n, median type-7 Q(0.5), population std. Power mean
M(p)=((1/n)*sum(f_i**p))**(1/p) for p in [-3,-2,-1,-0.5,0.5,1,2,3],
M(0)=exp(mean ln f_i); ratios M(p)/mu, successive increments in p order
[-3,-2,-1,-0.5,0,0.5,1,2,3], spread M(3)-M(-3); floats rounded 12dp,
all 0.0 if n==0 (ratios 0.0 if mu==0). Bands f<M(-1),
M(-1)<=f<M(0), M(0)<=f<mu, mu<=f<M(2), f>=M(2) use exact comparisons
before rounding; empty if n==0.
Code-only divergence pinned: no identifier-power-mean anchors in repo Markdown.
"""
import ast
import collections
import math
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "hw_interface_check.py"
PS = [-3, -2, -1, -0.5, 0, 0.5, 1, 2, 3]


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
        return (0.0, 0.0, 0.0, [0.0] * 9, [0.0] * 9, [0.0] * 8, 0.0,
                [[] for _ in range(5)], [0] * 5, [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)

    def power_mean(p):
        if p == 0:
            return math.exp(sum(math.log(f) for f in fs) / n)
        return (sum(f ** p for f in fs) / n) ** (1 / p)

    ms = [power_mean(p) for p in PS]
    ratios = [r(m / mu) if mu else 0.0 for m in ms]
    increments = [r(ms[i + 1] - ms[i]) for i in range(8)]
    bands = [sorted(x for x, f in freq.items() if f < ms[2]),
             sorted(x for x, f in freq.items() if ms[2] <= f < ms[4]),
             sorted(x for x, f in freq.items() if ms[4] <= f < mu),
             sorted(x for x, f in freq.items() if mu <= f < ms[7]),
             sorted(x for x, f in freq.items() if f >= ms[7])]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return (r(mu), r(med), r(s), [r(m) for m in ms], ratios, increments,
            r(ms[-1] - ms[0]), bands, [len(b) for b in bands], top)


class TestHwInterfaceCheckIdentPowerMean(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.mean, cls.median, cls.pop_std, cls.power_means, cls.ratios,
         cls.increments, cls.spread, cls.bands, cls.band_counts,
         cls.top_shares) = _profile(cls.freq)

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

    def test_power_means_ratios_increments(self):
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(self.median, 2.0)
        self.assertEqual(self.pop_std, 3.025411859636)
        self.assertEqual(self.power_means, [1.478439627744, 1.665154444755, 1.98479498595, 2.222921918776, 2.53071041723, 2.918498786805, 3.389830508475, 4.543574341486, 5.819815734688])
        self.assertEqual(self.ratios, [0.436139690185, 0.491220561203, 0.585514520855, 0.655761966039, 0.746559573083, 0.860957142108, 1.0, 1.340354430738, 1.716845641733])
        self.assertEqual(self.increments, [0.186714817011, 0.319640541194, 0.238126932827, 0.307788498454, 0.387788369575, 0.471331721669, 1.153743833011, 1.276241393202])
        self.assertEqual(self.spread, 4.341376106944)
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])

    def test_bands_top_bottom_fof(self):
        self.assertEqual(self.bands, [['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'], ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'], ['__file__', 'cols', 'freeze', 'isinstance', 'items', 'json', 'missing', 'resolve', 'sys'], ['Path', 'args', 'argv', 'good', 'i', 'print', 'suction', 'walk', 'x'], ['append', 'check', 'contract', 'errors', 'get', 'key', 'limits', 'parent', 'path', 'v', 'want']])
        self.assertEqual(self.band_counts, [16, 14, 9, 9, 11])
        self.assertEqual(self.ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('count', 1), ('dict', 1), ('dumps', 1), ('ensure_ascii', 1), ('enumerate', 1), ('exit', 1), ('file', 1), ('float', 1), ('isfinite', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})

    def test_no_documented_identifier_power_mean_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-power-mean" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
