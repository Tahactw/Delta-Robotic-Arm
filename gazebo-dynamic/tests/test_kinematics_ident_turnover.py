"""Identifier-turnover parity for kinematics.py (Issue #5180, static, no sim).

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
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "kinematics.py"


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


class TestKinematicsIdentTurnover(unittest.TestCase):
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
        self.assertEqual(len(self.ids), 201)
        self.assertEqual(len(self.distinct), 58)

    def test_minimum_and_maximum(self):
        maxf = max(self.freq.values())
        minf = min(self.freq.values())
        self.assertEqual(maxf, 26)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == maxf), ['np'])
        self.assertEqual(minf, 1)
        self.assertEqual(sorted(v for v in self.distinct if self.freq[v] == minf), ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])

    def test_turnover_profile(self):
        self.assertEqual(self.segments, [[51, 27, 0.529411764706, ['A', 'L1', 'L2', 'PHIS', 'Rb', 'Rp', 'S', 'ValueError', 'ZB', 'all', 'array', 'asarray', 'cos', 'd', 'deg2rad', 'du', 'elbows', 'float', 'ik', 'isfinite', 'np', 'p', 'phi', 'qs', 'shape', 'sin', 'u'], [['np', 8], ['p', 7], ['phi', 3], ['u', 3], ['A', 2]]], [50, 23, 0.46, ['L1', 'L2', 'L2e', 'ValueError', 'abs', 'array', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'h', 'h2', 'max', 'np', 'p', 'phi', 'r2', 'sin', 'sqrt', 't', 'u'], [['h2', 4], ['np', 4], ['ValueError', 3], ['d', 3], ['dt', 3]]], [50, 25, 0.5, ['L1', 'S', 'a', 'append', 'arctan2', 'array', 'b', 'base', 'c', 'cands', 'du', 'dz', 'e', 'elbows', 'h', 'h2', 'key', 'max', 'negb', 'np', 'perp', 'qs', 'r2', 'u', 'v'], [['np', 6], ['array', 4], ['a', 3], ['b', 3], ['base', 3]]], [50, 26, 0.52, ['A', 'PHIS', 'Rp', 'ValueError', '__name__', 'all', 'array', 'cos', 'e', 'elbows', 'enumerate', 'i', 'ik', 'isfinite', 'linalg', 'norm', 'np', 'p', 'phi', 'print', 'q', 'qs', 'rad2deg', 'round', 'sin', 'u'], [['np', 8], ['p', 5], ['i', 3], ['phi', 3], ['qs', 3]]]])
        self.assertEqual(self.pairs, [[1, 2, 12, 38, 0.315789473684, 0.48, 0.521739130435, 0.643564356436, 0.516336374067, 0.521159421729], [1, 3, 8, 44, 0.181818181818, 0.307692307692, 0.32, 0.722772277228, 0.434714020004, 0.43752550946], [1, 4, 16, 37, 0.432432432432, 0.603773584906, 0.615384615385, 0.366336633663, 0.817483010355, 0.817883299881], [2, 3, 11, 37, 0.297297297297, 0.458333333333, 0.478260869565, 0.66, 0.427480916031, 0.427593055247], [2, 4, 8, 41, 0.19512195122, 0.326530612245, 0.347826086957, 0.72, 0.433566433566, 0.435971561609], [3, 4, 6, 45, 0.133333333333, 0.235294117647, 0.24, 0.72, 0.472602739726, 0.474207204793]])
        self.assertEqual(self.all4, ['array', 'np', 'u'])
        self.assertEqual(self.exactly1, ['L2e', 'Rb', 'ZB', '__name__', 'a', 'abs', 'append', 'arctan2', 'asarray', 'b', 'base', 'cands', 'deg2rad', 'dt', 'enumerate', 'float', 'i', 'key', 'linalg', 'negb', 'norm', 'perp', 'print', 'q', 'rad2deg', 'round', 'shape', 'sqrt', 't', 'v'])
        self.assertEqual(self.kcounts, [30, 16, 9, 3])
        self.assertEqual([self.mean_j, self.mean_bc, self.half_j, self.half_bc],
                         [0.259298778297, 0.638778877888, 0.431034482759, 0.502487562189])
        self.assertEqual(self.mean, 3.465517241379)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 3.792985891595)
        self.assertEqual(self.top_shares, [0.129353233831, 0.323383084577, 0.452736318408])

    def test_lists_top_bottom_fof(self):
        self.assertEqual(self.lists, [['A', 'L1', 'ValueError', 'array', 'd', 'du', 'dz', 'e', 'h2', 'np', 'p', 'phi', 'qs', 'r2', 'u'], [], ['L2', 'L2e', 'PHIS', 'Rb', 'Rp', 'S', 'ZB', '__name__', 'a', 'abs', 'all', 'append', 'arctan2', 'asarray', 'b', 'base', 'c', 'cands', 'cos', 'deg2rad', 'dt', 'elbows', 'enumerate', 'float', 'h', 'i', 'ik', 'isfinite', 'key', 'linalg', 'max', 'negb', 'norm', 'perp', 'print', 'q', 'rad2deg', 'round', 'shape', 'sin', 'sqrt', 't', 'v']])
        self.assertEqual(self.counts, [15, 0, 43])
        self.assertEqual(self.ranked[:10], [('np', 26), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)])
        self.assertEqual(self.bottom[:10], [('__name__', 1), ('abs', 1), ('arctan2', 1), ('asarray', 1), ('deg2rad', 1), ('enumerate', 1), ('float', 1), ('key', 1), ('linalg', 1), ('norm', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1})

    def test_no_documented_identifier_turnover_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-turnover" in md.read_text(encoding="utf-8", errors="ignore"):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
