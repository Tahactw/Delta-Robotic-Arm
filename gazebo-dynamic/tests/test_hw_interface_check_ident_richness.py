"""Identifier-richness parity for hw_interface_check.py (Issue #5029, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
n=distinct (S_obs), N=total, f_i freq, F_k=#distinct with f_i==k,
mu=N/n (0.0 if n==0), median type-7 Q(0.5), population std.
Estimators: Chao1=n+F1^2/(2F2) (bias-corrected form if F2==0);
Chao1-BC=n+F1(F1-1)/(2(F2+1)); jackknife1=n+F1(N-1)/N;
jackknife2=n+F1(2N-3)/N-F2(N-2)^2/(N(N-1)); Good-Turing C=1-F1/N;
ACE rare f_i<=10, S_rare, S_abund=n-S_rare, N_rare=sum rare f_i,
C_ace=1-F1/N_rare, gamma2=max(S_rare/C_ace*sum(k(k-1)F_k,k=1..10)/
(N_rare(N_rare-1))-1,0), ACE=S_abund+S_rare/C_ace+F1/C_ace*gamma2.
Each 0.0 if denominator 0/undefined (N<=1 jackknife2/ACE; C_ace==0
ACE/gamma2 0.0). Ratios Chao1/n,Chao1-BC/n,jack1/n,jack2/n,ACE/n,
F1/n,F2/n,(Chao1-n)/n (0.0 if denominator 0); floats 12dp.
Lists f_i>mu, f_i==mu, f_i<mu (empty if n==0).
Code-only divergence pinned: no identifier-richness anchors in Markdown.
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
        return ([0.0] * 8, [0] * 6, 0.0, 0.0, 0.0, [0.0] * 8,
                [[] for _ in range(3)], [0] * 3, [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    big_f = collections.Counter(fs)
    f1, f2, f3 = big_f.get(1, 0), big_f.get(2, 0), big_f.get(3, 0)
    chao_bc = n + f1 * (f1 - 1) / (2 * (f2 + 1))
    chao = n + f1 * f1 / (2 * f2) if f2 else chao_bc
    jack1 = n + f1 * (total - 1) / total if total else 0.0
    jack2 = (n + f1 * (2 * total - 3) / total
             - f2 * (total - 2) ** 2 / (total * (total - 1))) if total > 1 else 0.0
    cover = 1 - f1 / total if total else 0.0
    rare = [f for f in fs if f <= 10]
    s_rare, s_abund, n_rare = len(rare), n - len(rare), sum(rare)
    c_ace = 1 - f1 / n_rare if n_rare else 0.0
    if n_rare > 1 and c_ace:
        gamma2 = max(s_rare / c_ace * sum(k * (k - 1) * big_f.get(k, 0)
                     for k in range(1, 11)) / (n_rare * (n_rare - 1)) - 1, 0)
        ace = s_abund + s_rare / c_ace + f1 / c_ace * gamma2
    else:
        gamma2, ace = 0.0, 0.0
    estimators = [chao, chao_bc, jack1, jack2, cover, ace, c_ace, gamma2]
    ratios = [chao / n, chao_bc / n, jack1 / n, jack2 / n, ace / n,
              f1 / n, f2 / n, (chao - n) / n]
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return ([r(x) for x in estimators], [s_rare, s_abund, n_rare, f1, f2, f3],
            r(mu), r(med), r(s), [r(x) for x in ratios], lists,
            [len(x) for x in lists], top)


class TestHwInterfaceCheckIdentRichness(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.estimators, cls.ints, cls.mean, cls.median, cls.pop_std,
         cls.ratios, cls.lists, cls.counts, cls.top_shares) = _profile(cls.freq)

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

    def test_richness_profile(self):
        self.assertEqual(self.estimators, [68.142857142857, 67.0, 74.92, 76.969648241206, 0.92, 69.548226262182, 0.905325443787, 0.259570494865])
        self.assertEqual(self.ints, [57, 2, 169, 16, 14, 9])
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(self.median, 2.0)
        self.assertEqual(self.pop_std, 3.025411859636)
        self.assertEqual(self.ratios, [1.154963680387, 1.135593220339, 1.269830508475, 1.304570309173, 1.178783495969, 0.271186440678, 0.237288135593, 0.154963680387])
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])

    def test_lists_top_bottom_fof(self):
        self.assertEqual(self.lists, [['Path', 'append', 'args', 'argv', 'check', 'contract', 'errors', 'get', 'good', 'i', 'key', 'limits', 'parent', 'path', 'print', 'suction', 'v', 'walk', 'want', 'x'], [], ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', '__file__', '__name__', 'bad', 'cols', 'count', 'dict', 'dumps', 'e', 'ensure_ascii', 'enumerate', 'exists', 'exit', 'file', 'float', 'freeze', 'isfinite', 'isinstance', 'items', 'json', 'k', 'len', 'list', 'loads', 'main', 'math', 'missing', 'names', 'range', 'read_text', 'resolve', 's', 'self_test', 'sorted', 'stderr', 'sys', 'text']])
        self.assertEqual(self.counts, [20, 0, 39])
        self.assertEqual(self.ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('count', 1), ('dict', 1), ('dumps', 1), ('ensure_ascii', 1), ('enumerate', 1), ('exit', 1), ('file', 1), ('float', 1), ('isfinite', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})

    def test_no_documented_identifier_richness_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-richness" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
