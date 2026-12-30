"""Identifier-yule parity for hw_interface_check.py (Issue #5359, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, n=distinct, f_i freq, V_k distinct count with f_i==k,
mu=N/n (0.0 if n==0), median type-7 Q(0.5), population std.
Indices [TTR,C,R,R_c,U,a2,S,K,1/K,repeat,hapax_type,hapax_token,dis]
per Issue formulas (12dp, 0.0 on invalid/zero denominator/log argument);
pairs [C-TTR,R-TTR,U-R,S-C,C/S,TTR/C,a2*U,K/10^4] from raw values.
Spectrum rows [k,V_k,V_k/n,k*V_k/N,k^2*V_k/sum_j(j^2*V_j)] by k asc.
Per identifier [id,f_i,c_i=f_i^2/sum_j(f_j^2)]; singleton/exactly-two/
eligible (f_i>=3) lists+counts; eligible c_i aggregate, bands
[0,0.001),[0.001,0.01),[0.01,0.05),[0.05,1.0], top/bottom-10 eligible.
Zero identifier-yule anchors in repo Markdown (code search
total_count=0) -- code-only divergence pinned, no anchors invented.
"""
import ast
import collections
import math
import pathlib
import unittest

TARGET = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "hw_interface_check.py"
MD_ANCHORS = []

def _profile(seq, freq):
    total = len(seq); n = len(freq)
    def r(x):
        v = round(x, 12); return 0.0 if v == 0 else v
    def safe(fn):
        try:
            v = fn()
        except (ValueError, ZeroDivisionError, OverflowError):
            return 0.0
        return v if math.isfinite(v) else 0.0
    def q50(vals):
        if not vals: return 0.0
        s = sorted(vals); h = (len(s) - 1) * 0.5
        lo, hi = math.floor(h), math.ceil(h)
        return s[lo] + (h - lo) * (s[hi] - s[lo])
    def mean(vals): return sum(vals) / len(vals) if vals else 0.0
    def pstd(vals, m=None):
        if not vals: return 0.0
        m = mean(vals) if m is None else m
        return math.sqrt(sum((v - m) ** 2 for v in vals) / len(vals))
    def agg4(vals):
        if not vals: return [0.0, 0.0, 0.0, 0.0]
        return [r(mean(vals)), r(q50(vals)), r(min(vals)), r(max(vals))]
    spectrum = collections.Counter(freq.values())
    V = {k: spectrum[k] for k in sorted(spectrum)}
    V1 = V.get(1, 0); V2 = V.get(2, 0)
    sumsq = sum(k * k * vk for k, vk in V.items())
    # Raw (unrounded) indices; pairwise values from raw, then rounded.
    TTR = safe(lambda: n / total)
    C = safe(lambda: math.log(n) / math.log(total)) if n > 0 and total > 1 else 0.0
    R = safe(lambda: n / math.sqrt(total))
    Rc = safe(lambda: n / math.sqrt(2 * total))
    U = safe(lambda: math.log(total) ** 2 / (math.log(total) - math.log(n))) if n > 0 and total > 1 else 0.0
    a2 = safe(lambda: (math.log(total) - math.log(n)) / math.log(total) ** 2) if n > 0 and total > 1 else 0.0
    S = safe(lambda: math.log(math.log(n)) / math.log(math.log(total))) if n > 1 and total > 1 else 0.0
    K = safe(lambda: 10 ** 4 * (sumsq - total) / (total * total))
    indices = [r(TTR), r(C), r(R), r(Rc), r(U), r(a2), r(S), r(K),
               r(1 / K) if K else 0.0,
               r((total - n) / total) if total else 0.0,
               r(V1 / n) if n else 0.0,
               r(V1 / total) if total else 0.0,
               r(V2 / n) if n else 0.0]
    pairs = [r(C - TTR), r(R - TTR), r(U - R), r(S - C),
             r(C / S) if S else 0.0, r(TTR / C) if C else 0.0,
             r(a2 * U), r(K / 10 ** 4)]
    spectrum_rows = [[k, vk, r(vk / n) if n else 0.0,
                      r(k * vk / total) if total else 0.0,
                      r(k * k * vk / sumsq) if sumsq else 0.0]
                     for k, vk in V.items()]
    per_id = [[x, freq[x], r(freq[x] * freq[x] / sumsq) if sumsq else 0.0]
              for x in sorted(freq)]
    singletons = sorted(x for x, f in freq.items() if f == 1)
    exactly_two = sorted(x for x, f in freq.items() if f == 2)
    eligible_ids = sorted(x for x, f in freq.items() if f >= 3)
    elig = [p for p in per_id if p[1] >= 3]
    cs = [p[2] for p in elig]
    bands = [sorted(p[0] for p in elig if p[2] < 0.001),
             sorted(p[0] for p in elig if 0.001 <= p[2] < 0.01),
             sorted(p[0] for p in elig if 0.01 <= p[2] < 0.05),
             sorted(p[0] for p in elig if 0.05 <= p[2] <= 1.0)]
    agg = [len(elig), agg4(cs)]
    top_elig = [[p[0], p[1], p[2]] for p in sorted(elig, key=lambda p: (-p[2], p[0]))[:10]]
    bot_elig = [[p[0], p[1], p[2]] for p in sorted(elig, key=lambda p: (p[2], p[0]))[:10]]
    if n == 0 or total == 0:
        return (indices, pairs, spectrum_rows, per_id, singletons, exactly_two,
                eligible_ids, [len(singletons), len(exactly_two), len(eligible_ids)],
                agg, bands, [len(x) for x in bands], top_elig, bot_elig,
                0.0, 0.0, 0.0, [[], [], []], [0, 0, 0], [0.0, 0.0, 0.0])
    mu = total / n; fs = sorted(freq.values())
    med = q50(fs); s = pstd(fs, mu)
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(kk, n)]) / total) for kk in (1, 5, 10)]
    return (indices, pairs, spectrum_rows, per_id, singletons, exactly_two,
            eligible_ids, [len(singletons), len(exactly_two), len(eligible_ids)],
            agg, bands, [len(x) for x in bands], top_elig, bot_elig,
            r(mu), r(med), r(s), lists, [len(x) for x in lists], top)


def _ids():
    tree = ast.parse(TARGET.read_text())
    out = []
    for idx, node in enumerate(ast.walk(tree)):
        v = None
        if isinstance(node, ast.Name):
            v = node.id
        elif isinstance(node, ast.arg):
            v = node.arg
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            v = node.name
        elif isinstance(node, ast.Attribute):
            v = node.attr
        elif isinstance(node, ast.keyword) and node.arg is not None:
            v = node.arg
        if v is not None:
            out.append((getattr(node, "lineno", 0), getattr(node, "col_offset", 0), idx, v))
    return [v for _, _, _, v in sorted(out)]


class TestHwInterfaceCheckIdentYule(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq = _ids()
        cls.freq = collections.Counter(cls.seq)
        (cls.indices, cls.pairs, cls.spectrum_rows, cls.per_id, cls.singletons,
         cls.exactly_two, cls.eligible_ids, cls.elig_counts, cls.agg, cls.bands,
         cls.band_counts, cls.top_elig, cls.bot_elig, cls.mean, cls.median,
         cls.pop_std, cls.lists, cls.counts, cls.top_shares) = _profile(cls.seq, cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.seq), 200)
        self.assertEqual(len(self.freq), 59)
        self.assertEqual(max(self.freq.values()), 16)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 16), ['get'])
        self.assertEqual(min(self.freq.values()), 1)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 1), ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(self.median, 2.0)
        self.assertEqual(self.pop_std, 3.025411859636)
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])

    def test_rankings(self):
        ranked = sorted(self.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        bottom = sorted(self.freq.items(), key=lambda kv: (kv[1], kv[0]))
        self.assertEqual(ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(bottom[:10], [('__name__', 1), ('count', 1), ('dict', 1), ('dumps', 1), ('ensure_ascii', 1), ('enumerate', 1), ('exit', 1), ('file', 1), ('float', 1), ('isfinite', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})
        self.assertEqual(self.lists, [['Path', 'append', 'args', 'argv', 'check', 'contract', 'errors', 'get', 'good', 'i', 'key', 'limits', 'parent', 'path', 'print', 'suction', 'v', 'walk', 'want', 'x'], [], ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', '__file__', '__name__', 'bad', 'cols', 'count', 'dict', 'dumps', 'e', 'ensure_ascii', 'enumerate', 'exists', 'exit', 'file', 'float', 'freeze', 'isfinite', 'isinstance', 'items', 'json', 'k', 'len', 'list', 'loads', 'main', 'math', 'missing', 'names', 'range', 'read_text', 'resolve', 's', 'self_test', 'sorted', 'stderr', 'sys', 'text']])
        self.assertEqual(self.counts, [20, 0, 39])

    def test_indices_pairs_spectrum(self):
        self.assertEqual(self.indices, [0.295, 0.769591015753, 4.171930009001, 2.95, 22.995272445097, 0.043487199484, 0.842930469297, 254.5, 0.003929273084, 0.705, 0.271186440678, 0.08, 0.237288135593])
        self.assertEqual(self.pairs, [0.474591015753, 3.876930009001, 18.823342436096, 0.073339453544, 0.912994658261, 0.383320483168, 1.0, 0.02545])
        self.assertEqual(self.spectrum_rows, [[1, 16, 0.271186440678, 0.08, 0.013136288998], [2, 14, 0.237288135593, 0.14, 0.045977011494], [3, 9, 0.152542372881, 0.135, 0.066502463054], [4, 9, 0.152542372881, 0.18, 0.118226600985], [5, 1, 0.016949152542, 0.025, 0.02052545156], [6, 3, 0.050847457627, 0.09, 0.088669950739], [7, 2, 0.033898305085, 0.07, 0.080459770115], [8, 2, 0.033898305085, 0.08, 0.105090311987], [9, 1, 0.016949152542, 0.045, 0.066502463054], [15, 1, 0.016949152542, 0.075, 0.184729064039], [16, 1, 0.016949152542, 0.08, 0.210180623974]])

    def test_per_id_eligible(self):
        self.assertEqual(self.per_id, [['EXPECTED', 2, 0.00328407225], ['PID', 2, 0.00328407225], ['Path', 4, 0.013136288998], ['REQUIRED_SIGNALS', 2, 0.00328407225], ['__file__', 3, 0.007389162562], ['__name__', 1, 0.000821018062], ['append', 9, 0.066502463054], ['args', 4, 0.013136288998], ['argv', 4, 0.013136288998], ['bad', 2, 0.00328407225], ['check', 5, 0.02052545156], ['cols', 3, 0.007389162562], ['contract', 6, 0.029556650246], ['count', 1, 0.000821018062], ['dict', 1, 0.000821018062], ['dumps', 1, 0.000821018062], ['e', 2, 0.00328407225], ['ensure_ascii', 1, 0.000821018062], ['enumerate', 1, 0.000821018062], ['errors', 15, 0.184729064039], ['exists', 2, 0.00328407225], ['exit', 1, 0.000821018062], ['file', 1, 0.000821018062], ['float', 1, 0.000821018062], ['freeze', 3, 0.007389162562], ['get', 16, 0.210180623974], ['good', 4, 0.013136288998], ['i', 4, 0.013136288998], ['isfinite', 1, 0.000821018062], ['isinstance', 3, 0.007389162562], ['items', 3, 0.007389162562], ['json', 3, 0.007389162562], ['k', 2, 0.00328407225], ['key', 8, 0.052545155993], ['len', 1, 0.000821018062], ['limits', 7, 0.040229885057], ['list', 1, 0.000821018062], ['loads', 2, 0.00328407225], ['main', 2, 0.00328407225], ['math', 1, 0.000821018062], ['missing', 3, 0.007389162562], ['names', 2, 0.00328407225], ['parent', 6, 0.029556650246], ['path', 8, 0.052545155993], ['print', 4, 0.013136288998], ['range', 1, 0.000821018062], ['read_text', 2, 0.00328407225], ['resolve', 3, 0.007389162562], ['s', 2, 0.00328407225], ['self_test', 2, 0.00328407225], ['sorted', 1, 0.000821018062], ['stderr', 1, 0.000821018062], ['suction', 4, 0.013136288998], ['sys', 3, 0.007389162562], ['text', 2, 0.00328407225], ['v', 7, 0.040229885057], ['walk', 4, 0.013136288998], ['want', 6, 0.029556650246], ['x', 4, 0.013136288998]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [0.032444368948, 0.013136288998, 0.007389162562, 0.210180623974]])
        self.assertEqual(self.bands, [[], ['__file__', 'cols', 'freeze', 'isinstance', 'items', 'json', 'missing', 'resolve', 'sys'], ['Path', 'args', 'argv', 'check', 'contract', 'good', 'i', 'limits', 'parent', 'print', 'suction', 'v', 'walk', 'want', 'x'], ['append', 'errors', 'get', 'key', 'path']])
        self.assertEqual(self.band_counts, [0, 9, 15, 5])
        self.assertEqual(self.top_elig, [['get', 16, 0.210180623974], ['errors', 15, 0.184729064039], ['append', 9, 0.066502463054], ['key', 8, 0.052545155993], ['path', 8, 0.052545155993], ['limits', 7, 0.040229885057], ['v', 7, 0.040229885057], ['contract', 6, 0.029556650246], ['parent', 6, 0.029556650246], ['want', 6, 0.029556650246]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 0.007389162562], ['cols', 3, 0.007389162562], ['freeze', 3, 0.007389162562], ['isinstance', 3, 0.007389162562], ['items', 3, 0.007389162562], ['json', 3, 0.007389162562], ['missing', 3, 0.007389162562], ['resolve', 3, 0.007389162562], ['sys', 3, 0.007389162562], ['Path', 4, 0.013136288998]])

    def test_no_md_anchors(self):
        self.assertEqual(MD_ANCHORS, [])
        root = pathlib.Path(__file__).resolve().parents[2]
        hits = []
        for md in root.rglob("*.md"):
            if ".git" in md.parts:
                continue
            if "identifier-yule" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
