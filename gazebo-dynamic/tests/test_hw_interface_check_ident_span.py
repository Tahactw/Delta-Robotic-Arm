"""Identifier-span parity for hw_interface_check.py (Issue #5239, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, n=distinct, f_i freq, p_i=f_i/N (0.0 if N==0), mu=N/n (0.0 if n==0),
median type-7 Q(0.5), population std. Positions 0-based in sequence.
Per distinct identifier: [id, sorted positions, first, last, span=last-first,
normalized span span/(N-1) (0.0 if N<=1), coverage (span+1)/N (0.0 if N==0),
density f_i/(span+1), midpoint (first+last)/2, normalized midpoint
midpoint/(N-1) (0.0 if N<=1), head gap first, tail gap (N-1)-last (0 if N==0)].
Singletons f_i==1, exactly-two f_i==2, span-eligible f_i>=2 lists+counts.
Aggregate eligible: [count, mean/median/min/max of span, normalized span,
coverage, density, normalized midpoint]; normalized-span bands <0.25,
[0.25,0.5), [0.5,0.75), >=0.75 lists+counts; density bands ==1.0, [0.5,1.0),
[0.1,0.5), <0.1 lists+counts; top/bottom-10 eligible by span (id asc tie)
[id,f_i,first,last,span,normalized span]; top/bottom-10 by density
[id,f_i,span,density].
Head/tail over all distinct: mean/median/min/max head gap and tail gap;
first-decile (first<ceil(N/10)) and last-decile (last>=N-ceil(N/10)) lists,
counts, intersection; touching position 0 / N-1 lists.
Lists f_i>mu, f_i==mu, f_i<mu. Floats rounded to 12dp.
Code-only divergence pinned: no identifier-span anchors in Markdown.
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
    for idx, node in enumerate(ast.walk(tree)):
        value = None
        if isinstance(node, ast.Name):
            value = node.id
        elif isinstance(node, ast.arg):
            value = node.arg
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            value = node.name
        elif isinstance(node, ast.Attribute):
            value = node.attr
        elif isinstance(node, ast.keyword) and node.arg is not None:
            value = node.arg
        if value is not None:
            out.append((getattr(node, "lineno", 0), getattr(node, "col_offset", 0), idx, value))
    return [v for _, _, _, v in sorted(out)]

def _profile(seq, freq):
    total = len(seq); n = len(freq)
    def r(x):
        v = round(x, 12); return 0.0 if v == 0 else v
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
    positions = {}
    for i, x in enumerate(seq): positions.setdefault(x, []).append(i)
    per_id = []
    for x in sorted(positions):
        pos = positions[x]; first, last = pos[0], pos[-1]; span = last - first
        nspan = span / (total - 1) if total > 1 else 0.0
        cov = (span + 1) / total if total else 0.0
        dens = freq[x] / (span + 1)
        mid = (first + last) / 2
        nmid = mid / (total - 1) if total > 1 else 0.0
        head = first; tail = (total - 1) - last if total else 0
        per_id.append([x, pos, first, last, span, r(nspan), r(cov), r(dens),
                       r(mid), r(nmid), head, tail])
    singletons = sorted(x for x, f in freq.items() if f == 1)
    exactly_two = sorted(x for x, f in freq.items() if f == 2)
    eligible_ids = sorted(x for x, f in freq.items() if f >= 2)
    elig = [p for p in per_id if freq[p[0]] >= 2]
    # indices: 0 id,4 span,5 nspan,6 cov,7 dens,9 nmid
    agg = [len(elig), agg4([p[4] for p in elig]), agg4([p[5] for p in elig]),
           agg4([p[6] for p in elig]), agg4([p[7] for p in elig]),
           agg4([p[9] for p in elig])]
    span_bands = [sorted(p[0] for p in elig if p[5] < 0.25),
                  sorted(p[0] for p in elig if 0.25 <= p[5] < 0.5),
                  sorted(p[0] for p in elig if 0.5 <= p[5] < 0.75),
                  sorted(p[0] for p in elig if p[5] >= 0.75)]
    dens_bands = [sorted(p[0] for p in elig if p[7] == 1.0),
                  sorted(p[0] for p in elig if 0.5 <= p[7] < 1.0),
                  sorted(p[0] for p in elig if 0.1 <= p[7] < 0.5),
                  sorted(p[0] for p in elig if p[7] < 0.1)]
    def span_row(p): return [p[0], freq[p[0]], p[2], p[3], p[4], p[5]]
    def dens_row(p): return [p[0], freq[p[0]], p[4], p[7]]
    top_span = [span_row(p) for p in sorted(elig, key=lambda p: (-p[4], p[0]))[:10]]
    bot_span = [span_row(p) for p in sorted(elig, key=lambda p: (p[4], p[0]))[:10]]
    top_dens = [dens_row(p) for p in sorted(elig, key=lambda p: (-p[7], p[0]))[:10]]
    bot_dens = [dens_row(p) for p in sorted(elig, key=lambda p: (p[7], p[0]))[:10]]
    head_agg = agg4([p[10] for p in per_id]); tail_agg = agg4([p[11] for p in per_id])
    dec = math.ceil(total / 10) if total else 0
    first_dec = sorted(p[0] for p in per_id if p[2] < dec)
    last_dec = sorted(p[0] for p in per_id if total and p[3] >= total - dec)
    both_dec = sorted(set(first_dec) & set(last_dec))
    touch_first = sorted(p[0] for p in per_id if p[2] == 0)
    touch_last = sorted(p[0] for p in per_id if total and p[3] == total - 1)
    head_tail = [head_agg, tail_agg, first_dec, last_dec, both_dec,
                 [len(first_dec), len(last_dec), len(both_dec)],
                 touch_first, touch_last]
    if n == 0 or total == 0:
        return (per_id, singletons, exactly_two, eligible_ids,
                [len(singletons), len(exactly_two), len(eligible_ids)],
                agg, span_bands, [len(x) for x in span_bands],
                dens_bands, [len(x) for x in dens_bands],
                top_span, bot_span, top_dens, bot_dens, head_tail,
                0.0, 0.0, 0.0, [[], [], []], [0, 0, 0], [0.0, 0.0, 0.0])
    mu = total / n; fs = sorted(freq.values())
    med = q50(fs); s = pstd(fs, mu)
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) for k in (1, 5, 10)]
    return (per_id, singletons, exactly_two, eligible_ids,
            [len(singletons), len(exactly_two), len(eligible_ids)],
            agg, span_bands, [len(x) for x in span_bands],
            dens_bands, [len(x) for x in dens_bands],
            top_span, bot_span, top_dens, bot_dens, head_tail,
            r(mu), r(med), r(s), lists, [len(x) for x in lists], top)


class TestHwInterfaceCheckIdentSpan(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.per_id, cls.singletons, cls.exactly_two, cls.eligible_ids,
         cls.elig_counts, cls.agg, cls.span_bands, cls.span_band_counts,
         cls.dens_bands, cls.dens_band_counts, cls.top_span, cls.bot_span,
         cls.top_dens, cls.bot_dens, cls.head_tail, cls.mean, cls.median,
         cls.pop_std, cls.lists, cls.counts,
         cls.top_shares) = _profile(cls.ids, cls.freq)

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

    def test_span_profile(self):
        self.assertEqual(self.per_id, [['EXPECTED', [0, 26], 0, 26, 26, 0.130653266332, 0.135, 0.074074074074, 13.0, 0.065326633166, 0, 173], ['PID', [1, 41], 1, 41, 40, 0.201005025126, 0.205, 0.048780487805, 21.0, 0.105527638191, 1, 158], ['Path', [141, 147, 168, 174], 141, 174, 33, 0.165829145729, 0.17, 0.117647058824, 157.5, 0.791457286432, 141, 25], ['REQUIRED_SIGNALS', [2, 13], 2, 13, 11, 0.05527638191, 0.06, 0.166666666667, 7.5, 0.037688442211, 2, 186], ['__file__', [142, 148, 175], 142, 175, 33, 0.165829145729, 0.17, 0.088235294118, 158.5, 0.79648241206, 142, 24], ['__name__', [196], 196, 196, 0, 0.0, 0.005, 1.0, 196.0, 0.984924623116, 196, 3], ['append', [16, 31, 47, 61, 70, 74, 85, 96, 130], 16, 130, 114, 0.572864321608, 0.575, 0.078260869565, 73.0, 0.366834170854, 16, 69], ['args', [160, 165, 169, 170], 160, 170, 10, 0.050251256281, 0.055, 0.363636363636, 165.0, 0.829145728643, 160, 29], ['argv', [159, 161, 162, 163], 159, 163, 4, 0.020100502513, 0.025, 0.8, 161.0, 0.809045226131, 159, 36], ['bad', [149, 151], 149, 151, 2, 0.010050251256, 0.015, 0.666666666667, 150.0, 0.753768844221, 149, 48], ['check', [3, 150, 153, 155, 184], 3, 184, 181, 0.909547738693, 0.91, 0.027472527473, 93.5, 0.469849246231, 3, 15], ['cols', [76, 80, 81], 76, 81, 5, 0.025125628141, 0.03, 0.5, 78.5, 0.394472361809, 76, 118], ['contract', [4, 11, 22, 78, 122, 126], 4, 126, 122, 0.613065326633, 0.615, 0.048780487805, 65.0, 0.326633165829, 4, 73], ['count', [128], 128, 128, 0, 0.0, 0.005, 1.0, 128.0, 0.643216080402, 128, 71], ['dict', [101], 101, 101, 0, 0.0, 0.005, 1.0, 101.0, 0.507537688442, 101, 98], ['dumps', [124], 124, 124, 0, 0.0, 0.005, 1.0, 124.0, 0.623115577889, 124, 75], ['e', [189, 192], 189, 192, 3, 0.015075376884, 0.02, 0.5, 190.5, 0.957286432161, 189, 7], ['ensure_ascii', [127], 127, 127, 0, 0.0, 0.005, 1.0, 127.0, 0.638190954774, 127, 72], ['enumerate', [115], 115, 115, 0, 0.0, 0.005, 1.0, 115.0, 0.577889447236, 115, 84], ['errors', [5, 17, 32, 48, 62, 71, 75, 86, 97, 131, 132, 183, 190, 194, 195], 5, 195, 190, 0.954773869347, 0.955, 0.078534031414, 100.0, 0.502512562814, 5, 4], ['exists', [143, 176], 143, 176, 33, 0.165829145729, 0.17, 0.058823529412, 159.5, 0.801507537688, 143, 23], ['exit', [197], 197, 197, 0, 0.0, 0.005, 1.0, 197.0, 0.989949748744, 197, 2], ['file', [180], 180, 180, 0, 0.0, 0.005, 1.0, 180.0, 0.904522613065, 180, 19], ['float', [92], 92, 92, 0, 0.0, 0.005, 1.0, 92.0, 0.462311557789, 92, 107], ['freeze', [55, 59, 60], 55, 60, 5, 0.025125628141, 0.03, 0.5, 57.5, 0.288944723618, 55, 139], ['get', [7, 10, 21, 27, 34, 42, 43, 50, 51, 56, 57, 64, 66, 68, 72, 77], 7, 77, 70, 0.35175879397, 0.355, 0.225352112676, 42.0, 0.211055276382, 7, 122], ['good', [134, 152, 154, 156], 134, 156, 22, 0.110552763819, 0.115, 0.173913043478, 145.0, 0.72864321608, 134, 43], ['i', [82, 83, 113, 120], 82, 120, 38, 0.190954773869, 0.195, 0.102564102564, 101.0, 0.507537688442, 82, 79], ['isfinite', [93], 93, 93, 0, 0.0, 0.005, 1.0, 93.0, 0.467336683417, 93, 106], ['isinstance', [90, 99, 110], 90, 110, 20, 0.100502512563, 0.105, 0.142857142857, 100.0, 0.502512562814, 90, 89], ['items', [25, 40, 104], 25, 104, 79, 0.396984924623, 0.4, 0.0375, 64.5, 0.324120603015, 25, 95], ['json', [125, 136, 186], 125, 186, 61, 0.306532663317, 0.31, 0.048387096774, 155.5, 0.781407035176, 125, 13], ['k', [102, 109], 102, 109, 7, 0.035175879397, 0.04, 0.25, 105.5, 0.530150753769, 102, 90], ['key', [23, 29, 33, 36, 38, 45, 49, 53], 23, 53, 30, 0.150753768844, 0.155, 0.258064516129, 38.0, 0.190954773869, 23, 146], ['len', [79], 79, 79, 0, 0.0, 0.005, 1.0, 79.0, 0.396984924623, 79, 120], ['limits', [20, 28, 35, 44, 52, 58, 65], 20, 65, 45, 0.226130653266, 0.23, 0.152173913043, 42.5, 0.213567839196, 20, 134], ['list', [112], 112, 112, 0, 0.0, 0.005, 1.0, 112.0, 0.562814070352, 112, 87], ['loads', [135, 185], 135, 185, 50, 0.251256281407, 0.255, 0.039215686275, 160.0, 0.804020100503, 135, 14], ['main', [158, 199], 158, 199, 41, 0.206030150754, 0.21, 0.047619047619, 178.5, 0.896984924623, 158, 0], ['math', [94], 94, 94, 0, 0.0, 0.005, 1.0, 94.0, 0.472361809045, 94, 105], ['missing', [12, 15, 19], 12, 19, 7, 0.035175879397, 0.04, 0.375, 15.5, 0.077889447236, 12, 180], ['names', [6, 14], 6, 14, 8, 0.040201005025, 0.045, 0.222222222222, 10.0, 0.050251256281, 6, 185], ['parent', [138, 139, 144, 145, 171, 172], 138, 172, 34, 0.170854271357, 0.175, 0.171428571429, 155.0, 0.778894472362, 138, 27], ['path', [89, 98, 108, 119, 167, 177, 179, 188], 89, 188, 99, 0.497487437186, 0.5, 0.08, 138.5, 0.695979899497, 89, 11], ['print', [157, 178, 191, 193], 157, 193, 36, 0.180904522613, 0.185, 0.108108108108, 175.0, 0.879396984925, 157, 6], ['range', [84], 84, 84, 0, 0.0, 0.005, 1.0, 84.0, 0.422110552764, 84, 115], ['read_text', [137, 187], 137, 187, 50, 0.251256281407, 0.255, 0.039215686275, 162.0, 0.814070351759, 137, 12], ['resolve', [140, 146, 173], 140, 173, 33, 0.165829145729, 0.17, 0.088235294118, 156.5, 0.786432160804, 140, 26], ['s', [8, 9], 8, 9, 1, 0.005025125628, 0.01, 1.0, 8.5, 0.042713567839, 8, 190], ['self_test', [133, 166], 133, 166, 33, 0.165829145729, 0.17, 0.058823529412, 149.5, 0.751256281407, 133, 33], ['sorted', [18], 18, 18, 0, 0.0, 0.005, 1.0, 18.0, 0.090452261307, 18, 181], ['stderr', [181], 181, 181, 0, 0.0, 0.005, 1.0, 181.0, 0.909547738693, 181, 18], ['suction', [63, 67, 69, 73], 63, 73, 10, 0.050251256281, 0.055, 0.363636363636, 68.0, 0.341708542714, 63, 126], ['sys', [164, 182, 198], 164, 198, 34, 0.170854271357, 0.175, 0.085714285714, 181.0, 0.909547738693, 164, 1], ['text', [123, 129], 123, 129, 6, 0.030150753769, 0.035, 0.285714285714, 126.0, 0.633165829146, 123, 70], ['v', [88, 91, 95, 100, 105, 111, 116], 88, 116, 28, 0.140703517588, 0.145, 0.241379310345, 102.0, 0.51256281407, 88, 83], ['walk', [87, 106, 117, 121], 87, 121, 34, 0.170854271357, 0.175, 0.114285714286, 104.0, 0.522613065327, 87, 78], ['want', [24, 30, 37, 39, 46, 54], 24, 54, 30, 0.150753768844, 0.155, 0.193548387097, 39.0, 0.195979899497, 24, 145], ['x', [103, 107, 114, 118], 103, 118, 15, 0.075376884422, 0.08, 0.25, 110.5, 0.55527638191, 103, 81]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['EXPECTED', 'PID', 'Path', 'REQUIRED_SIGNALS', '__file__', 'append', 'args', 'argv', 'bad', 'check', 'cols', 'contract', 'e', 'errors', 'exists', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'k', 'key', 'limits', 'loads', 'main', 'missing', 'names', 'parent', 'path', 'print', 'read_text', 'resolve', 's', 'self_test', 'suction', 'sys', 'text', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 43])
        self.assertEqual(self.agg, [43, [40.302325581395, 33.0, 1, 190], [0.202524249153, 0.165829145729, 0.005025125628, 0.954773869347], [0.206511627907, 0.17, 0.01, 0.955], [0.215640383191, 0.142857142857, 0.027472527473, 1.0], [0.52407385766, 0.522613065327, 0.037688442211, 0.957286432161]])
        self.assertEqual(self.span_bands, [['EXPECTED', 'PID', 'Path', 'REQUIRED_SIGNALS', '__file__', 'args', 'argv', 'bad', 'cols', 'e', 'exists', 'freeze', 'good', 'i', 'isinstance', 'k', 'key', 'limits', 'main', 'missing', 'names', 'parent', 'print', 'resolve', 's', 'self_test', 'suction', 'sys', 'text', 'v', 'walk', 'want', 'x'], ['get', 'items', 'json', 'loads', 'path', 'read_text'], ['append', 'contract'], ['check', 'errors']])
        self.assertEqual(self.span_band_counts, [33, 6, 2, 2])
        self.assertEqual(self.dens_bands, [['s'], ['argv', 'bad', 'cols', 'e', 'freeze'], ['Path', 'REQUIRED_SIGNALS', 'args', 'get', 'good', 'i', 'isinstance', 'k', 'key', 'limits', 'missing', 'names', 'parent', 'print', 'suction', 'text', 'v', 'walk', 'want', 'x'], ['EXPECTED', 'PID', '__file__', 'append', 'check', 'contract', 'errors', 'exists', 'items', 'json', 'loads', 'main', 'path', 'read_text', 'resolve', 'self_test', 'sys']])
        self.assertEqual(self.dens_band_counts, [1, 5, 20, 17])
        self.assertEqual(self.top_span, [['errors', 15, 5, 195, 190, 0.954773869347], ['check', 5, 3, 184, 181, 0.909547738693], ['contract', 6, 4, 126, 122, 0.613065326633], ['append', 9, 16, 130, 114, 0.572864321608], ['path', 8, 89, 188, 99, 0.497487437186], ['items', 3, 25, 104, 79, 0.396984924623], ['get', 16, 7, 77, 70, 0.35175879397], ['json', 3, 125, 186, 61, 0.306532663317], ['loads', 2, 135, 185, 50, 0.251256281407], ['read_text', 2, 137, 187, 50, 0.251256281407]])
        self.assertEqual(self.bot_span, [['s', 2, 8, 9, 1, 0.005025125628], ['bad', 2, 149, 151, 2, 0.010050251256], ['e', 2, 189, 192, 3, 0.015075376884], ['argv', 4, 159, 163, 4, 0.020100502513], ['cols', 3, 76, 81, 5, 0.025125628141], ['freeze', 3, 55, 60, 5, 0.025125628141], ['text', 2, 123, 129, 6, 0.030150753769], ['k', 2, 102, 109, 7, 0.035175879397], ['missing', 3, 12, 19, 7, 0.035175879397], ['names', 2, 6, 14, 8, 0.040201005025]])
        self.assertEqual(self.top_dens, [['s', 2, 1, 1.0], ['argv', 4, 4, 0.8], ['bad', 2, 2, 0.666666666667], ['cols', 3, 5, 0.5], ['e', 2, 3, 0.5], ['freeze', 3, 5, 0.5], ['missing', 3, 7, 0.375], ['args', 4, 10, 0.363636363636], ['suction', 4, 10, 0.363636363636], ['text', 2, 6, 0.285714285714]])
        self.assertEqual(self.bot_dens, [['check', 5, 181, 0.027472527473], ['items', 3, 79, 0.0375], ['loads', 2, 50, 0.039215686275], ['read_text', 2, 50, 0.039215686275], ['main', 2, 41, 0.047619047619], ['json', 3, 61, 0.048387096774], ['PID', 2, 40, 0.048780487805], ['contract', 6, 122, 0.048780487805], ['exists', 2, 33, 0.058823529412], ['self_test', 2, 33, 0.058823529412]])
        self.assertEqual(self.head_tail, [[93.881355932203, 101.0, 0.0, 197], [75.745762711864, 75.0, 0.0, 190], ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'append', 'check', 'contract', 'errors', 'get', 'missing', 'names', 's', 'sorted'], ['__name__', 'check', 'e', 'errors', 'exit', 'file', 'json', 'loads', 'main', 'path', 'print', 'read_text', 'stderr', 'sys'], ['check', 'errors'], [12, 14, 2], ['EXPECTED'], ['main']])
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

    def test_no_documented_identifier_span_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-span" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
