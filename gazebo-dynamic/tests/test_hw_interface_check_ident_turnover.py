"""Identifier-turnover parity for hw_interface_check.py (Issue #5179, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
n=distinct, N=total, f_i freq, p_i=f_i/N (0.0 if N==0), mu=N/n (0.0 if n==0),
median type-7 Q(0.5), population std.
Split occurrence sequence into 4 contiguous quartile segments as evenly
as possible (sizes differ by at most 1, earlier segments get remainder).
Per segment: [count, distinct, distinct/count ratio, sorted distinct list,
top-5 [identifier, freq] by freq desc, identifier asc].
Per unordered segment pair (6): [i, j, intersection, union, Jaccard,
Sorensen-Dice, Simpson overlap, Bray-Curtis dissimilarity on frequency
vectors over union, Morisita-Horn similarity, cosine similarity],
empty cases 0.0 as specified in Issue, floats rounded to 12dp.
Also: identifiers in all 4 / exactly 1 segment, k=1..4 presence counts,
mean pairwise Jaccard/Bray-Curtis, first-half vs second-half
Jaccard/Bray-Curtis. Lists f_i>mu, f_i==mu, f_i<mu.
Code-only divergence pinned: no identifier-turnover anchors in Markdown.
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


def _q50(fs):
    if not fs:
        return 0.0
    h = (len(fs) - 1) * 0.5
    lo, hi = math.floor(h), math.ceil(h)
    return fs[lo] + (h - lo) * (fs[hi] - fs[lo])

def _profile(seq, freq):
    total = len(seq)
    n = len(freq)
    def r(x):
        v = round(x, 12)
        return 0.0 if v == 0 else v
    base, rem = divmod(total, 4)
    sizes = [base + (1 if i < rem else 0) for i in range(4)]
    segs, pos = [], 0
    for sz in sizes:
        segs.append(seq[pos:pos + sz]); pos += sz
    seg_freq = [collections.Counter(s) for s in segs]
    seg_sets = [set(s) for s in segs]
    segments = []
    for s, f in zip(segs, seg_freq):
        top5 = [[k, v] for k, v in sorted(f.items(), key=lambda kv: (-kv[1], kv[0]))[:5]]
        segments.append([len(s), len(f), r(len(f) / len(s)) if s else 0.0, sorted(f), top5])
    def pair(a, b):
        A, B = seg_sets[a], seg_sets[b]
        fa, fb = seg_freq[a], seg_freq[b]
        inter, union = len(A & B), len(A | B)
        jac = inter / union if union else 0.0
        dice = 2 * inter / (len(A) + len(B)) if (len(A) + len(B)) else 0.0
        simp = inter / min(len(A), len(B)) if min(len(A), len(B)) else 0.0
        keys = A | B
        den = sum(fa.values()) + sum(fb.values())
        bc = sum(abs(fa.get(k, 0) - fb.get(k, 0)) for k in keys) / den if den else 0.0
        if not fa or not fb:
            mh = 0.0
        else:
            sa, sb = sum(fa.values()), sum(fb.values())
            mh = (2 * sum(fa.get(k, 0) * fb.get(k, 0) for k in keys)
                  / ((sum(v * v for v in fa.values()) / sa ** 2
                      + sum(v * v for v in fb.values()) / sb ** 2) * sa * sb))
        na = math.sqrt(sum(v * v for v in fa.values()))
        nb = math.sqrt(sum(v * v for v in fb.values()))
        cos = sum(fa.get(k, 0) * fb.get(k, 0) for k in keys) / (na * nb) if na and nb else 0.0
        return [a + 1, b + 1, inter, union, r(jac), r(dice), r(simp), r(bc), r(mh), r(cos)]
    pairs = [pair(a, b) for a in range(4) for b in range(a + 1, 4)]
    presence = {x: sum(1 for s in seg_sets if x in s) for x in freq}
    all4 = sorted(x for x, c in presence.items() if c == 4)
    exactly1 = sorted(x for x, c in presence.items() if c == 1)
    kcounts = [sum(1 for c in presence.values() if c == k) for k in range(1, 5)]
    mean_j = r(sum(p[4] for p in pairs) / 6) if pairs else 0.0
    mean_bc = r(sum(p[7] for p in pairs) / 6) if pairs else 0.0
    first, second = seq[:sizes[0] + sizes[1]], seq[sizes[0] + sizes[1]:]
    # half metrics via temporary segment swap
    saved_sets, saved_freq = seg_sets[:], seg_freq[:]
    seg_sets[0], seg_sets[1] = set(first), set(second)
    seg_freq[0], seg_freq[1] = collections.Counter(first), collections.Counter(second)
    half = pair(0, 1)
    seg_sets[:], seg_freq[:] = saved_sets, saved_freq
    if n == 0 or total == 0:
        return (segments, pairs, all4, exactly1, kcounts, mean_j, mean_bc,
                half[4], half[7], 0.0, 0.0, 0.0, [[], [], []], [0, 0, 0], [0.0, 0.0, 0.0])
    mu = total / n
    fs = sorted(freq.values())
    med = _q50(fs)
    s = math.sqrt(sum((f - mu) ** 2 for f in fs) / n)
    lists = [sorted(x for x, f in freq.items() if f > mu),
             sorted(x for x, f in freq.items() if f == mu),
             sorted(x for x, f in freq.items() if f < mu)]
    desc = sorted(fs, reverse=True)
    top = [r(sum(desc[:min(k, n)]) / total) for k in (1, 5, 10)]
    return (segments, pairs, all4, exactly1, kcounts, mean_j, mean_bc,
            half[4], half[7], r(mu), r(med), r(s), lists,
            [len(x) for x in lists], top)


class TestHwInterfaceCheckIdentTurnover(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)
        cls.ranked = sorted(cls.freq.items(), key=lambda kv: (-kv[1], kv[0]))
        cls.bottom = sorted(cls.freq.items(), key=lambda kv: (kv[1], kv[0]))
        (cls.segments, cls.pairs, cls.all4, cls.exactly1, cls.kcounts,
         cls.mean_j, cls.mean_bc, cls.half_j, cls.half_bc, cls.mean,
         cls.median, cls.pop_std, cls.lists, cls.counts,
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

    def test_turnover_profile(self):
        self.assertEqual(self.segments, [[50, 16, 0.32, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'append', 'check', 'contract', 'errors', 'get', 'items', 'key', 'limits', 'missing', 'names', 's', 'sorted', 'want'], [['get', 7], ['key', 7], ['want', 5], ['errors', 4], ['limits', 4]]], [50, 20, 0.4, ['append', 'cols', 'contract', 'errors', 'float', 'freeze', 'get', 'i', 'isfinite', 'isinstance', 'key', 'len', 'limits', 'math', 'path', 'range', 'suction', 'v', 'walk', 'want'], [['get', 9], ['append', 5], ['errors', 5], ['suction', 4], ['cols', 3]]], [50, 29, 0.58, ['Path', '__file__', 'append', 'bad', 'contract', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'errors', 'exists', 'good', 'i', 'isinstance', 'items', 'json', 'k', 'list', 'loads', 'parent', 'path', 'read_text', 'resolve', 'self_test', 'text', 'v', 'walk', 'x'], [['parent', 4], ['v', 4], ['x', 4], ['walk', 3], ['Path', 2]]], [50, 24, 0.48, ['Path', '__file__', '__name__', 'args', 'argv', 'bad', 'check', 'e', 'errors', 'exists', 'exit', 'file', 'good', 'json', 'loads', 'main', 'parent', 'path', 'print', 'read_text', 'resolve', 'self_test', 'stderr', 'sys'], [['args', 4], ['argv', 4], ['check', 4], ['errors', 4], ['path', 4]]]])
        self.assertEqual(self.pairs, [[1, 2, 7, 29, 0.241379310345, 0.388888888889, 0.4375, 0.6, 0.606796116505, 0.606824716704], [1, 3, 4, 41, 0.09756097561, 0.177777777778, 0.25, 0.88, 0.11875, 0.124483824361], [1, 4, 2, 38, 0.052631578947, 0.1, 0.125, 0.9, 0.114285714286, 0.116373516029], [2, 3, 8, 41, 0.19512195122, 0.326530612245, 0.4, 0.74, 0.26582278481, 0.277859465113], [2, 4, 2, 42, 0.047619047619, 0.090909090909, 0.1, 0.88, 0.161849710983, 0.164512452007], [3, 4, 13, 40, 0.325, 0.490566037736, 0.541666666667, 0.66, 0.330708661417, 0.33303977684]])
        self.assertEqual(self.all4, ['errors'])
        self.assertEqual(self.exactly1, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', '__name__', 'args', 'argv', 'cols', 'count', 'dict', 'dumps', 'e', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'freeze', 'isfinite', 'k', 'len', 'list', 'main', 'math', 'missing', 'names', 'print', 'range', 's', 'sorted', 'stderr', 'suction', 'sys', 'text', 'x'])
        self.assertEqual(self.kcounts, [34, 21, 3, 1])
        self.assertEqual([self.mean_j, self.mean_bc, self.half_j, self.half_bc],
                         [0.15988547729, 0.776666666667, 0.169491525424, 0.8])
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

    def test_no_documented_identifier_turnover_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-turnover" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
