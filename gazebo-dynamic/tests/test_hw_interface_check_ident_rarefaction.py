"""Identifier-rarefaction parity for hw_interface_check.py (Issue #5089, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), distinct case-sensitively.
n=distinct, N=total, f_i freq, mu=N/n (0.0 if n==0),
median type-7 Q(0.5), population std.
Sample sizes: sorted unique m in {1,2,3,5,10,25,50,floor(N/4),
floor(N/2),floor(3N/4),N} with 1<=m<=N (empty if N==0).
q_i=C(N-f_i,m)/C(N,m) (C(a,b)=0 if a<b or a<0), computed by the stable
product prod_k (a-k)/(N-k); E[S_m]=sum_i(1-q_i);
Heck Var(S_m)=sum_i q_i(1-q_i)+2*sum_{i<j}(q_ij-q_i*q_j),
q_ij=C(N-f_i-f_j,m)/C(N,m), grouped by equal frequencies;
sd=sqrt(max(Var,0)). Rows pin [m,E,Var,sd,E/n,E/m,increment vs prev m]
(0.0 increment for first m), floats rounded to 12dp.
Lists f_i>mu, f_i==mu, f_i<mu (empty if n==0).
Code-only divergence pinned: no identifier-rarefaction anchors in Markdown.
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

def _q(a, total, m):
    # C(a,m)/C(total,m); 0 if a<m or a<0, stable product form
    if a < m or a < 0:
        return 0.0
    out = 1.0
    for k in range(m):
        out *= (a - k) / (total - k)
    return out


def _profile(freq):
    total = sum(freq.values())
    n = len(freq)
    def r(x):
        v = round(x, 12)
        return 0.0 if v == 0 else v
    if n == 0 or total == 0:
        return ([], 0.0, 0.0, 0.0, [[] for _ in range(3)], [0] * 3,
                [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    fof = collections.Counter(fs)
    ms = sorted({m for m in (1, 2, 3, 5, 10, 25, 50, total // 4,
                             total // 2, (3 * total) // 4, total)
                 if 1 <= m <= total})
    rows = []
    prev = None
    for m in ms:
        qf = {f: _q(total - f, total, m) for f in fof}
        expected = sum(c * (1 - qf[f]) for f, c in fof.items())
        var = sum(c * qf[f] * (1 - qf[f]) for f, c in fof.items())
        pair = 0.0
        items = sorted(fof.items())
        for i, (f, c) in enumerate(items):
            if c > 1:
                pair += (c * (c - 1) / 2) * (_q(total - 2 * f, total, m)
                                              - qf[f] * qf[f])
            for g, d in items[i + 1:]:
                pair += c * d * (_q(total - f - g, total, m)
                                 - qf[f] * qf[g])
        var += 2 * pair
        if abs(var) < 1e-12:
            var = 0.0
        sd = math.sqrt(max(var, 0.0))
        inc = 0.0 if prev is None else expected - prev
        rows.append([m, r(expected), r(var), r(sd),
                     r(expected / n) if n else 0.0, r(expected / m), r(inc)])
        prev = expected
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) if total else 0.0
           for k in (1, 5, 10)]
    return (rows, r(mu), r(med), r(s), lists,
            [len(x) for x in lists], top)


class TestHwInterfaceCheckIdentRarefaction(unittest.TestCase):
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

    def test_rarefaction_profile(self):
        self.assertEqual(self.rows, [[1, 1.0, 0.0, 0.0, 0.016949152542, 1.0, 0.0], [2, 1.974422110553, 0.024923661019, 0.157872293385, 0.033464781535, 0.987211055276, 0.974422110553], [3, 2.924329221867, 0.072070491887, 0.268459479041, 0.049564902066, 0.974776407289, 0.949907111314], [5, 4.754576306595, 0.223117760936, 0.472353427992, 0.080586039095, 0.950915261319, 1.830247084728], [10, 8.965648944414, 0.834023741057, 0.913249002768, 0.1519601516, 0.896564894441, 4.211072637819], [25, 19.206993768273, 3.231317755216, 1.797586647485, 0.325542267259, 0.768279750731, 10.241344823859], [50, 31.249580275381, 5.862321337034, 2.421223107653, 0.529653902973, 0.624991605508, 12.042586507108], [100, 45.768461443156, 5.9970737398, 2.448892349574, 0.77573663463, 0.457684614432, 14.518881167775], [150, 53.970316888644, 3.399939947689, 1.843892607417, 0.914751133706, 0.359802112591, 8.201855445488], [200, 59.0, 0.0, 0.0, 1.0, 0.295, 5.029683111356]])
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

    def test_no_documented_identifier_rarefaction_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-rarefaction" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
