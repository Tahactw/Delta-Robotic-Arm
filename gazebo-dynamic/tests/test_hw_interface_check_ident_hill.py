"""Identifier-hill parity for hw_interface_check.py (Issue #5119, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
n=distinct, N=total, f_i freq, p_i=f_i/N (0.0 if N==0), mu=N/n (0.0 if n==0),
median type-7 Q(0.5), population std.
Hill numbers for q in {0,0.5,1,1.5,2,3,4,inf}:
^qD=(sum p_i^q)^(1/(1-q)) for q not in {1,inf}; ^0D=n;
^1D=exp(-sum p_i*ln(p_i)) (0.0 if n==0); ^infD=1/max(p_i) (0.0 if N==0).
Renyi H_q=ln(^qD) (0.0 if ^qD==0). Rows pin per q in order (inf as "inf"):
[q, ^qD, H_q, ^qD/n (0.0 if n==0), ^qD/^prevD (1.0 for q=0; 0.0 if prev 0)],
floats rounded to 12dp.
Lists f_i>mu, f_i==mu, f_i<mu.
Code-only divergence pinned: no identifier-hill anchors in Markdown.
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
    def r(x):
        v = round(x, 12)
        return 0.0 if v == 0 else v
    if n == 0 or total == 0:
        rows = [[q, 0.0, 0.0, 0.0, 1.0 if i == 0 else 0.0]
                for i, q in enumerate((0, 0.5, 1, 1.5, 2, 3, 4, "inf"))]
        return rows, 0.0, 0.0, 0.0, [[], [], []], [0, 0, 0], [0.0, 0.0, 0.0]
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    ps = [f / total for f in fs]
    ds = []
    for q in (0, 0.5, 1, 1.5, 2, 3, 4, "inf"):
        if q == 0:
            d = float(n)
        elif q == 1:
            d = math.exp(-sum(p * math.log(p) for p in ps))
        elif q == "inf":
            d = 1.0 / max(ps)
        else:
            d = sum(p ** q for p in ps) ** (1.0 / (1.0 - q))
        ds.append(d)
    rows = []
    for i, (q, d) in enumerate(zip((0, 0.5, 1, 1.5, 2, 3, 4, "inf"), ds)):
        h = math.log(d) if d else 0.0
        ratio = 1.0 if i == 0 else (d / ds[i - 1] if ds[i - 1] else 0.0)
        rows.append([q, r(d), r(h), r(d / n), r(ratio)])
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) for k in (1, 5, 10)]
    return rows, r(mu), r(med), r(s), lists, [len(x) for x in lists], top


class TestHwInterfaceCheckIdentHill(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.rows, cls.mean, cls.median, cls.pop_std,
         cls.lists, cls.counts, cls.top_shares) = _profile(cls.freq)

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

    def test_hill_profile(self):
        self.assertEqual(self.rows, [[0, 59.0, 4.077537443906, 1.0, 1.0], [0.5, 50.796471384349, 3.927826891234, 0.860957142108, 0.860957142108], [1, 43.622881365092, 3.775581814646, 0.739370870595, 0.858777788619], [1.5, 37.639320103419, 3.628049251414, 0.637954578024, 0.862834341189], [2, 32.840722495895, 3.491669284826, 0.556622415185, 0.872511044452], [3, 26.227393737983, 3.266804427066, 0.444532097254, 0.798624139322], [4, 22.340214717489, 3.106388404942, 0.378647707076, 0.851789352029], ['inf', 12.5, 2.525728644308, 0.21186440678, 0.559529089495]])
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(self.median, 2.0)
        self.assertEqual(self.pop_std, 3.025411859636)
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])

    def test_lists_top_bottom_fof(self):
        self.assertEqual(self.lists, [['Path', 'append', 'args', 'argv', 'check', 'contract', 'errors', 'get', 'good', 'i', 'key', 'limits', 'parent', 'path', 'print', 'suction', 'v', 'walk', 'want', 'x'], [], ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', '__file__', '__name__', 'bad', 'cols', 'count', 'dict', 'dumps', 'e', 'ensure_ascii', 'enumerate', 'exists', 'exit', 'file', 'float', 'freeze', 'isfinite', 'isinstance', 'items', 'json', 'k', 'len', 'list', 'loads', 'main', 'math', 'missing', 'names', 'range', 'read_text', 'resolve', 's', 'self_test', 'sorted', 'stderr', 'sys', 'text']])
        self.assertEqual(self.counts, [20, 0, 39])
        self.assertEqual(self.ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('count', 1), ('dict', 1), ('dumps', 1), ('ensure_ascii', 1), ('enumerate', 1), ('exit', 1), ('file', 1), ('float', 1), ('isfinite', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})

    def test_no_documented_identifier_hill_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-hill" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
