"""Identifier-mtld parity for hw_interface_check.py (Issue #5389, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
Sequence S, N=total, n=distinct, f_i freq, mu=N/n (0.0 if n==0),
median type-7 Q(0.5), population std, floats rounded to 12dp.
MTLD threshold 0.72 forward on S and backward on reversed(S) per Issue:
full-factor count/lengths/mean/min/max, final partial t/distinct/TTR,
partial factor (1-TTR)/(1-0.72), total factors, MTLD=N/factors;
summary mean/abs-diff/backward-forward ratio from raw MTLD values.
MATTR windows (10,25,50,100): count/mean/min/max/median window TTR;
pairs MATTR(10)-MATTR(100) mean diff, MATTR(100)/MATTR(10) mean ratio.
HD-D s=min(42,N), p_i=1-C(N-f_i,s)/C(N,s) exact binomials (term 0.0
when N-f_i<s, p_i=0.0 when s==0), HD-D=sum(p_i)/s; per-id [id,f_i,p_i],
eligible (f_i>=3) p_i aggregate over rounded p_i, bands [0,0.25),
[0.25,0.5),[0.5,0.75),[0.75,1.0], top/bottom-10 eligible.
Zero identifier-mtld anchors in repo Markdown (code search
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
    def q(vals, p):
        if not vals: return 0.0
        s = sorted(vals); h = (len(s) - 1) * p
        lo, hi = math.floor(h), math.ceil(h)
        return s[lo] + (h - lo) * (s[hi] - s[lo])
    def mean(vals): return sum(vals) / len(vals) if vals else 0.0
    def pstd(vals, m=None):
        if not vals: return 0.0
        m = mean(vals) if m is None else m
        return math.sqrt(sum((v - m) ** 2 for v in vals) / len(vals))
    def agg4(vals):
        if not vals: return [0.0, 0.0, 0.0, 0.0]
        return [r(mean(vals)), r(q(vals, 0.5)), r(min(vals)), r(max(vals))]
    # MTLD threshold 0.72, forward and backward; raw values rounded at pin.
    def mtld(tokens):
        lengths = []; t = 0; types = set()
        for tok in tokens:
            t += 1; types.add(tok)
            if t > 0 and len(types) / t <= 0.72:
                lengths.append(t); t = 0; types = set()
        if t > 0:
            pttr = len(types) / t
            partial = (1 - pttr) / (1 - 0.72)
        else:
            pttr = 0.0; partial = 0.0
        factors = len(lengths) + partial
        value = total / factors if total and factors else 0.0
        row = [len(lengths), lengths,
               r(mean(lengths)) if lengths else 0.0,
               r(min(lengths)) if lengths else 0.0,
               r(max(lengths)) if lengths else 0.0,
               t, len(types), r(pttr), r(partial), r(factors), r(value)]
        return row, value
    fwd, fwd_v = mtld(seq)
    bwd, bwd_v = mtld(list(reversed(seq)))
    mtld_rows = [fwd, bwd]
    mtld_summary = [r((fwd_v + bwd_v) / 2), r(abs(fwd_v - bwd_v)),
                    r(bwd_v / fwd_v) if fwd_v else 0.0]
    # MATTR windows.
    mattr_rows = []; mattr_means = {}
    for w in (10, 25, 50, 100):
        if w > total:
            mattr_rows.append([w, 0, 0.0, 0.0, 0.0, 0.0]); mattr_means[w] = 0.0
            continue
        ttrs = [len(set(seq[i:i + w])) / w for i in range(total - w + 1)]
        mattr_means[w] = mean(ttrs)
        mattr_rows.append([w, len(ttrs), r(mean(ttrs)), r(min(ttrs)),
                           r(max(ttrs)), r(q(ttrs, 0.5))])
    mattr_pairs = [r(mattr_means[10] - mattr_means[100]),
                   r(mattr_means[100] / mattr_means[10]) if mattr_means[10] else 0.0]
    # HD-D, s = min(42, N), exact binomials.
    s = min(42, total)
    def prob(f):
        if s == 0: return 0.0
        if total - f < s: return 1.0
        return 1 - math.comb(total - f, s) / math.comb(total, s)
    per_id = [[x, freq[x], r(prob(freq[x]))] for x in sorted(freq)]
    sum_p = sum(prob(f) for f in freq.values())
    hdd = [s, r(sum_p), r(sum_p / s) if s else 0.0]
    singletons = sorted(x for x, f in freq.items() if f == 1)
    exactly_two = sorted(x for x, f in freq.items() if f == 2)
    eligible_ids = sorted(x for x, f in freq.items() if f >= 3)
    elig = [p for p in per_id if p[1] >= 3]
    ps = [p[2] for p in elig]
    bands = [sorted(p[0] for p in elig if 0 <= p[2] < 0.25),
             sorted(p[0] for p in elig if 0.25 <= p[2] < 0.5),
             sorted(p[0] for p in elig if 0.5 <= p[2] < 0.75),
             sorted(p[0] for p in elig if 0.75 <= p[2] <= 1.0)]
    agg = [len(elig), agg4(ps)]
    top_elig = [[p[0], p[1], p[2]] for p in sorted(elig, key=lambda p: (-p[2], p[0]))[:10]]
    bot_elig = [[p[0], p[1], p[2]] for p in sorted(elig, key=lambda p: (p[2], p[0]))[:10]]
    ttr = r(n / total) if total else 0.0
    if n == 0 or total == 0:
        return (mtld_rows, mtld_summary, mattr_rows, mattr_pairs, hdd, per_id,
                singletons, exactly_two, eligible_ids,
                [len(singletons), len(exactly_two), len(eligible_ids)],
                agg, bands, [len(x) for x in bands], top_elig, bot_elig,
                ttr, 0.0, 0.0, 0.0, [[], [], []], [0, 0, 0], [0.0, 0.0, 0.0])
    mu = total / n; fs = sorted(freq.values())
    med = q(fs, 0.5); sd = pstd(fs, mu)
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(kk, n)]) / total) for kk in (1, 5, 10)]
    return (mtld_rows, mtld_summary, mattr_rows, mattr_pairs, hdd, per_id,
            singletons, exactly_two, eligible_ids,
            [len(singletons), len(exactly_two), len(eligible_ids)],
            agg, bands, [len(x) for x in bands], top_elig, bot_elig,
            ttr, r(mu), r(med), r(sd), lists, [len(x) for x in lists], top)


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


class TestHwInterfaceCheckIdentMtld(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq = _ids()
        cls.freq = collections.Counter(cls.seq)
        (cls.mtld_rows, cls.mtld_summary, cls.mattr_rows, cls.mattr_pairs,
         cls.hdd, cls.per_id, cls.singletons, cls.exactly_two,
         cls.eligible_ids, cls.elig_counts, cls.agg, cls.bands,
         cls.band_counts, cls.top_elig, cls.bot_elig, cls.ttr, cls.mean,
         cls.median, cls.pop_std, cls.lists, cls.counts,
         cls.top_shares) = _profile(cls.seq, cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.seq), 200)
        self.assertEqual(len(self.freq), 59)
        self.assertEqual(max(self.freq.values()), 16)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 16), ['get'])
        self.assertEqual(min(self.freq.values()), 1)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v] == 1), ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.ttr, 0.295)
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

    def test_mtld(self):
        self.assertEqual(self.mtld_rows, [[19, [14, 17, 9, 12, 7, 2, 7, 6, 10, 14, 12, 12, 24, 9, 9, 7, 2, 21, 2], 10.315789473684, 2, 24, 4, 4, 1.0, 0.0, 19.0, 10.526315789474], [19, [10, 25, 3, 3, 6, 12, 3, 25, 13, 12, 13, 6, 3, 9, 7, 12, 9, 19, 2], 10.105263157895, 2, 25, 8, 8, 1.0, 0.0, 19.0, 10.526315789474]])
        self.assertEqual(self.mtld_summary, [10.526315789474, 0.0, 1.0])

    def test_mattr(self):
        self.assertEqual(self.mattr_rows, [[10, 191, 0.735078534031, 0.4, 1.0, 0.7], [25, 176, 0.538636363636, 0.32, 0.8, 0.56], [50, 151, 0.426225165563, 0.22, 0.6, 0.44], [100, 101, 0.369702970297, 0.28, 0.44, 0.4]])
        self.assertEqual(self.mattr_pairs, [0.365375563734, 0.502943499478])

    def test_hdd_eligible_anchors(self):
        self.assertEqual(self.hdd, [42, 27.895423926502, 0.664176760155])
        self.assertEqual(self.per_id, [['EXPECTED', 2, 0.376733668342], ['PID', 2, 0.376733668342], ['Path', 4, 0.613634315246], ['REQUIRED_SIGNALS', 2, 0.376733668342], ['__file__', 3, 0.508941678087], ['__name__', 1, 0.21], ['append', 9, 0.885929973358], ['args', 4, 0.613634315246], ['argv', 4, 0.613634315246], ['bad', 2, 0.376733668342], ['check', 5, 0.696426961979], ['cols', 3, 0.508941678087], ['contract', 6, 0.761811924015], ['count', 1, 0.21], ['dict', 1, 0.21], ['dumps', 1, 0.21], ['e', 2, 0.376733668342], ['ensure_ascii', 1, 0.21], ['enumerate', 1, 0.21], ['errors', 15, 0.97486614882], ['exists', 2, 0.376733668342], ['exit', 1, 0.21], ['file', 1, 0.21], ['float', 1, 0.21], ['freeze', 3, 0.508941678087], ['get', 16, 0.980572212331], ['good', 4, 0.613634315246], ['i', 4, 0.613634315246], ['isfinite', 1, 0.21], ['isinstance', 3, 0.508941678087], ['items', 3, 0.508941678087], ['json', 3, 0.508941678087], ['k', 2, 0.376733668342], ['key', 8, 0.853990365899], ['len', 1, 0.21], ['limits', 7, 0.813378414692], ['list', 1, 0.21], ['loads', 2, 0.376733668342], ['main', 2, 0.376733668342], ['math', 1, 0.21], ['missing', 3, 0.508941678087], ['names', 2, 0.376733668342], ['parent', 6, 0.761811924015], ['path', 8, 0.853990365899], ['print', 4, 0.613634315246], ['range', 1, 0.21], ['read_text', 2, 0.376733668342], ['resolve', 3, 0.508941678087], ['s', 2, 0.376733668342], ['self_test', 2, 0.376733668342], ['sorted', 1, 0.21], ['stderr', 1, 0.21], ['suction', 4, 0.613634315246], ['sys', 3, 0.508941678087], ['text', 2, 0.376733668342], ['v', 7, 0.813378414692], ['walk', 4, 0.613634315246], ['want', 6, 0.761811924015], ['x', 4, 0.613634315246]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [0.664177674818, 0.613634315246, 0.508941678087, 0.980572212331]])
        self.assertEqual(self.bands, [[], [], ['Path', '__file__', 'args', 'argv', 'check', 'cols', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'missing', 'print', 'resolve', 'suction', 'sys', 'walk', 'x'], ['append', 'contract', 'errors', 'get', 'key', 'limits', 'parent', 'path', 'v', 'want']])
        self.assertEqual(self.band_counts, [0, 0, 19, 10])
        self.assertEqual(self.top_elig, [['get', 16, 0.980572212331], ['errors', 15, 0.97486614882], ['append', 9, 0.885929973358], ['key', 8, 0.853990365899], ['path', 8, 0.853990365899], ['limits', 7, 0.813378414692], ['v', 7, 0.813378414692], ['contract', 6, 0.761811924015], ['parent', 6, 0.761811924015], ['want', 6, 0.761811924015]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 0.508941678087], ['cols', 3, 0.508941678087], ['freeze', 3, 0.508941678087], ['isinstance', 3, 0.508941678087], ['items', 3, 0.508941678087], ['json', 3, 0.508941678087], ['missing', 3, 0.508941678087], ['resolve', 3, 0.508941678087], ['sys', 3, 0.508941678087], ['Path', 4, 0.613634315246]])
        self.assertEqual(MD_ANCHORS, [])
        root = pathlib.Path(__file__).resolve().parents[2]
        hits = []
        for md in root.rglob("*.md"):
            if ".git" in md.parts:
                continue
            if "identifier-mtld" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
