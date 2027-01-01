"""Static parity contract (#5384): scripts/closure_report.py
identifier-mtld sequential lexical-diversity profile vs
documented identifier-mtld anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence, ordered by (lineno, col_offset) of the owning
node with collection order as tie-break; identifiers are
distinct case-sensitively, exactly as written; ordered
sequence S, N = total occurrences, n = distinct
identifiers, f_i = frequency of distinct identifier i,
mu = N/n (0.0 if n==0), median is type-7 Q(0.5),
population std as usual).

MTLD (threshold 0.72), computed separately forward on S
and backward on reversed(S): walk tokens maintaining the
current factor's token count t and distinct-type set;
after each token, if t>0 and len(types)/t <= 0.72, close
a full factor (record its length t), reset t and types.
At end, if t>0, partial factor =
(1 - len(types)/t) / (1 - 0.72), else 0.0; total factors
= full-factor count + partial factor; MTLD = N / total
factors (0.0 if N==0 or total factors==0). Pinned per
direction, floats rounded to 12 decimal places:
full-factor count, ordered full-factor length list,
mean/minimum/maximum full-factor length (0.0 if none),
final partial-factor token count, final partial-factor
distinct count, final partial-factor TTR (0.0 if t==0),
partial factor value, total factors, MTLD. Also mean of
forward/backward MTLD, their absolute difference, and
backward/forward ratio (12dp, 0.0 on zero denominator),
from raw values.

MATTR: for each window w in (10, 25, 50, 100) with
w <= N, TTR of every contiguous length-w window of S
(step 1); pinned w, window count, mean/minimum/maximum/
median (type-7) window TTR, floats rounded to 12dp.
For w > N, w with window count 0 and all statistics
0.0. Also MATTR(10)-MATTR(100) mean difference and
MATTR(100)/MATTR(10) mean ratio (12dp, 0.0 on zero
denominator), from raw means.

HD-D: s = min(42, N). For each distinct identifier i,
p_i = 1 - C(N-f_i, s)/C(N, s) using exact integer
binomials (math.comb; term is 0.0 when N-f_i < s, and
p_i = 0.0 when s==0). HD-D = (sum_i p_i)/s (0.0 if
s==0). Pinned s, sum_i p_i, HD-D, floats rounded to
12dp. Per-identifier p_i rounded to 12dp where pinned;
aggregate over eligible identifiers (f_i>=3; all
zero/empty if none), from raw p_i: eligible count,
mean/median/minimum/maximum p_i (12dp), counts and
sorted identifier lists by raw p_i in [0,0.25),
[0.25,0.5), [0.5,0.75), [0.75,1.0], top-10 eligible
ranked by raw p_i descending with identifier ascending
tie-break including f_i and rounded p_i, bottom-10
eligible ranked by raw p_i ascending with identifier
ascending tie-break including f_i and rounded p_i.

Also overall TTR n/N, mu, median, population std
(12dp); counts and sorted lists with f_i > mu,
f_i == mu, f_i < mu; total and distinct identifiers,
maximum/minimum frequency with sorted lists at each,
top-1/top-5/top-10 frequency shares (sum of largest k
frequencies / N, k capped at n; 0.0 if N==0) rounded
to 12dp, top-10 ranked by frequency descending with
identifier ascending tie-break including frequency,
bottom-10 ranked by frequency ascending with identifier
ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-mtld`` anchors in
repo Markdown docs (exact set; no anchors invented).
Integer counts stay exact. Stdlib only; target script
is parsed as text, never imported/executed.
"""
import ast
import hashlib
import math
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "closure_report.py"

EXPECTED_TOTAL = 345
EXPECTED_DISTINCT = 102
EXPECTED_MAX_FREQUENCY = 26
EXPECTED_MAX_SORTED = ['path']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['ArgumentParser',
 'DictReader',
 'OSError',
 '__doc__',
 '__file__',
 '__name__',
 'abspath',
 'action',
 'append',
 'argparse',
 'ceil',
 'description',
 'dirname',
 'encoding',
 'exc',
 'exit',
 'floor',
 'format',
 'get',
 'group',
 'hashlib',
 'help',
 'hexdigest',
 'items',
 'iter',
 'join',
 'md5',
 'nargs',
 'newline',
 'parse_args',
 're',
 'read',
 'search',
 'strip',
 'update']
EXPECTED_MTLD_FORWARD = (32,
 [9,
  7,
  13,
  7,
  17,
  6,
  6,
  16,
  6,
  20,
  13,
  24,
  20,
  6,
  20,
  7,
  2,
  2,
  7,
  17,
  7,
  6,
  6,
  13,
  3,
  2,
  2,
  17,
  3,
  24,
  14,
  19],
 10.65625,
 2.0,
 24.0,
 4,
 4,
 1.0,
 0.0,
 32.0,
 10.78125)
EXPECTED_MTLD_BACKWARD = (32,
 [21,
  7,
  14,
  35,
  9,
  3,
  3,
  12,
  7,
  5,
  13,
  3,
  7,
  6,
  2,
  6,
  16,
  2,
  10,
  6,
  30,
  12,
  14,
  25,
  19,
  6,
  10,
  7,
  7,
  6,
  9,
  7],
 10.59375,
 2.0,
 35.0,
 6,
 6,
 1.0,
 0.0,
 32.0,
 10.78125)
EXPECTED_MTLD_COMBINED = (10.78125, 0.0, 1.0)
EXPECTED_MATTR = [(10, 336, 0.738988095238, 0.3, 1.0, 0.8),
 (25, 321, 0.595763239875, 0.4, 0.84, 0.6),
 (50, 296, 0.514459459459, 0.34, 0.66, 0.52),
 (100, 246, 0.42512195122, 0.29, 0.51, 0.44)]
EXPECTED_MATTR_PAIR = (0.313866144019, 0.575275777728)
EXPECTED_HDD = (42, 31.069623012464, 0.739752928868)
EXPECTED_AGGREGATE = (44,
 (0.489601690397, 0.443025698707, 0.32338065661, 0.97019253362),
 [(0, []),
  (28,
   ['ValueError',
    'abs',
    'add_argument',
    'args',
    'basename',
    'count',
    'dict',
    'digests',
    'fieldnames',
    'handle',
    'header',
    'high',
    'int',
    'len',
    'line',
    'low',
    'match',
    'paths',
    'rank',
    'raw',
    'reader',
    'seed_label',
    'seen',
    'self_test',
    'sorted',
    'summarize',
    'sys',
    'warn_mm']),
  (11,
   ['COLUMN',
    'digest',
    'fail_mm',
    'list',
    'ordered',
    'os',
    'parser',
    'print',
    't',
    'thresholds',
    'worst']),
  (5, ['float', 'path', 'stats', 'str', 'values'])],
 [('path', 26, 0.97019253362),
  ('values', 18, 0.909318207311),
  ('stats', 15, 0.863396017423),
  ('str', 12, 0.795032576296),
  ('float', 11, 0.765550960558),
  ('print', 10, 0.731943931013),
  ('ordered', 8, 0.650034304122),
  ('os', 8, 0.650034304122),
  ('digest', 7, 0.600377009436),
  ('fail_mm', 7, 0.600377009436)],
 [('abs', 3, 0.32338065661),
  ('count', 3, 0.32338065661),
  ('dict', 3, 0.32338065661),
  ('digests', 3, 0.32338065661),
  ('fieldnames', 3, 0.32338065661),
  ('header', 3, 0.32338065661),
  ('high', 3, 0.32338065661),
  ('line', 3, 0.32338065661),
  ('match', 3, 0.32338065661),
  ('raw', 3, 0.32338065661)])
EXPECTED_SUMMARY = [0.295652173913, 3.382352941176, 2.0, 3.741772982411]
EXPECTED_BANDS = {'above_mean': ['COLUMN',
                'ValueError',
                'add_argument',
                'args',
                'basename',
                'digest',
                'fail_mm',
                'float',
                'handle',
                'int',
                'len',
                'list',
                'low',
                'ordered',
                'os',
                'parser',
                'path',
                'paths',
                'print',
                'rank',
                'reader',
                'seed_label',
                'seen',
                'stats',
                'str',
                't',
                'thresholds',
                'values',
                'worst'],
 'at_mean': [],
 'below_mean': ['ArgumentParser',
                'DictReader',
                'OSError',
                '__doc__',
                '__file__',
                '__name__',
                'abs',
                'abspath',
                'action',
                'append',
                'argparse',
                'argv',
                'ceil',
                'chunk',
                'count',
                'csv',
                'default',
                'default_paths',
                'description',
                'dict',
                'digests',
                'dirname',
                'encoding',
                'exc',
                'exit',
                'fieldnames',
                'file',
                'file_digest',
                'floor',
                'format',
                'get',
                'glob',
                'group',
                'hashlib',
                'header',
                'help',
                'here',
                'hexdigest',
                'high',
                'items',
                'iter',
                'join',
                'line',
                'main',
                'match',
                'math',
                'max',
                'md5',
                'nargs',
                'newline',
                'open',
                'parse_args',
                'pattern',
                'pct',
                'percentile',
                'raw',
                're',
                'read',
                'read_closure',
                'report',
                'row',
                'search',
                'self_test',
                'sorted',
                'stderr',
                'strip',
                'sum',
                'summarize',
                'sys',
                'type',
                'update',
                'v',
                'warn_mm']}
EXPECTED_BAND_COUNTS = {'above_mean': 29, 'at_mean': 0, 'below_mean': 73}
EXPECTED_TOP_SHARES = [0.075362318841, 0.23768115942, 0.353623188406]
EXPECTED_TOP10 = [(1, 'path', 26),
 (2, 'values', 18),
 (3, 'stats', 15),
 (4, 'str', 12),
 (5, 'float', 11),
 (6, 'print', 10),
 (7, 'ordered', 8),
 (8, 'os', 8),
 (9, 'digest', 7),
 (10, 'fail_mm', 7)]
EXPECTED_BOTTOM10 = [(1, 'ArgumentParser', 1),
 (2, 'DictReader', 1),
 (3, 'OSError', 1),
 (4, '__doc__', 1),
 (5, '__file__', 1),
 (6, '__name__', 1),
 (7, 'abspath', 1),
 (8, 'action', 1),
 (9, 'append', 1),
 (10, 'argparse', 1)]
EXPECTED_FREQUENCY_OF_FREQUENCIES = {1: 35,
 2: 23,
 3: 15,
 4: 7,
 5: 6,
 6: 3,
 7: 5,
 8: 2,
 10: 1,
 11: 1,
 12: 1,
 15: 1,
 18: 1,
 26: 1}
EXPECTED_FIRST = 'COLUMN'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = (
    "8be901ba155e4de52dcae184d6c3db4b640894330599a14b61b982332f1ed7db")
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0


def identifier_stream():
    tree = ast.parse(SCRIPT.read_text())
    found = []

    def walk(node):
        ident = None
        if isinstance(node, ast.Name):
            ident = node.id
        elif isinstance(node, ast.arg):
            ident = node.arg
        elif isinstance(node, (ast.FunctionDef,
                               ast.AsyncFunctionDef,
                               ast.ClassDef)):
            ident = node.name
        elif isinstance(node, ast.Attribute):
            ident = node.attr
        elif isinstance(node, ast.keyword) \
                and node.arg is not None:
            ident = node.arg
        if ident is not None:
            found.append((node.lineno, node.col_offset,
                          len(found), ident))
        for child in ast.iter_child_nodes(node):
            walk(child)

    walk(tree)
    found.sort(key=lambda item: item[:3])
    return [item[3] for item in found]


def frequencies(ids):
    return Counter(ids)


def at_frequency(ids, frequency):
    return sorted(x for x, f in frequencies(ids).items()
                  if f == frequency)


def median_of(vals):
    if not vals:
        return 0.0
    vals = sorted(vals)
    n = len(vals)
    h = (n - 1) * 0.5
    lo = math.floor(h)
    hi = math.ceil(h)
    return vals[lo] + (h - lo) * (vals[hi] - vals[lo])


def rounded(value):
    return (round(value, 12) or 0.0) \
        if isinstance(value, float) else value


def mean_of(vals):
    return sum(vals) / len(vals) if vals else 0.0


def pop_std(vals):
    if not vals:
        return 0.0
    mu = mean_of(vals)
    return math.sqrt(
        sum((v - mu) ** 2 for v in vals) / len(vals))


def stats4(vals):
    if not vals:
        return (0.0, 0.0, 0.0, 0.0)
    return (rounded(mean_of(vals)),
            rounded(float(median_of(vals))),
            rounded(float(min(vals))),
            rounded(float(max(vals))))


def mtld_direction(seq):
    lengths = []
    types = set()
    t = 0
    for token in seq:
        t += 1
        types.add(token)
        if t > 0 and len(types) / t <= 0.72:
            lengths.append(t)
            t = 0
            types = set()
    total = len(seq)
    if t > 0:
        partial_ttr = len(types) / t
        partial = (1.0 - partial_ttr) / (1.0 - 0.72)
    else:
        partial_ttr = 0.0
        partial = 0.0
    factors = len(lengths) + partial
    mtld = total / factors if total and factors else 0.0
    pinned = (
        len(lengths), lengths,
        rounded(float(mean_of(lengths))) if lengths
        else 0.0,
        rounded(float(min(lengths))) if lengths else 0.0,
        rounded(float(max(lengths))) if lengths else 0.0,
        t, len(types), rounded(float(partial_ttr)),
        rounded(float(partial)), rounded(float(factors)),
        rounded(float(mtld)))
    return pinned, mtld


def mtld_profile(ids):
    freq = frequencies(ids)
    total = len(ids)
    distinct = len(freq)
    forward, forward_mtld = mtld_direction(ids)
    backward, backward_mtld = mtld_direction(
        list(reversed(ids)))
    combined = (
        rounded((forward_mtld + backward_mtld) / 2.0),
        rounded(abs(forward_mtld - backward_mtld)),
        rounded(backward_mtld / forward_mtld
                if forward_mtld else 0.0))
    mattr = []
    mattr_means = {}
    for w in (10, 25, 50, 100):
        if w <= total:
            ttrs = [len(set(ids[i:i + w])) / w
                    for i in range(total - w + 1)]
            mattr_means[w] = mean_of(ttrs)
            mattr.append((
                w, len(ttrs), rounded(mean_of(ttrs)),
                rounded(float(min(ttrs))),
                rounded(float(max(ttrs))),
                rounded(float(median_of(ttrs)))))
        else:
            mattr_means[w] = 0.0
            mattr.append((w, 0, 0.0, 0.0, 0.0, 0.0))
    mattr_pair = (
        rounded(mattr_means[10] - mattr_means[100]),
        rounded(mattr_means[100] / mattr_means[10]
                if mattr_means[10] else 0.0))
    s = min(42, total)
    raw_p = {}
    for ident, f in freq.items():
        if s == 0:
            raw_p[ident] = 0.0
        elif total - f < s:
            raw_p[ident] = 1.0
        else:
            raw_p[ident] = 1.0 - (
                math.comb(total - f, s)
                / math.comb(total, s))
    sum_p = sum(raw_p.values())
    hdd = (s, rounded(float(sum_p)),
           rounded(sum_p / s if s else 0.0))
    eligible = sorted(x for x, f in freq.items() if f >= 3)
    if eligible:
        bands_p = [
            sorted(x for x in eligible if raw_p[x] < 0.25),
            sorted(x for x in eligible
                   if 0.25 <= raw_p[x] < 0.5),
            sorted(x for x in eligible
                   if 0.5 <= raw_p[x] < 0.75),
            sorted(x for x in eligible
                   if 0.75 <= raw_p[x] <= 1.0)]
        top = sorted(eligible,
                     key=lambda x: (-raw_p[x], x))[:10]
        bottom = sorted(eligible,
                        key=lambda x: (raw_p[x], x))[:10]
        aggregate = (
            len(eligible),
            stats4([raw_p[x] for x in eligible]),
            [(len(band), band) for band in bands_p],
            [(x, freq[x], rounded(raw_p[x])) for x in top],
            [(x, freq[x], rounded(raw_p[x]))
             for x in bottom])
    else:
        aggregate = (
            0, (0.0, 0.0, 0.0, 0.0),
            [(0, []), (0, []), (0, []), (0, [])],
            [], [])
    if total and distinct:
        mu = total / distinct
        vals = list(freq.values())
        summary = [rounded(distinct / total), rounded(mu),
                   rounded(float(median_of(vals))),
                   rounded(pop_std(vals))]
        bands = {
            "above_mean": sorted(
                x for x, f in freq.items()
                if f * distinct > total),
            "at_mean": sorted(
                x for x, f in freq.items()
                if f * distinct == total),
            "below_mean": sorted(
                x for x, f in freq.items()
                if f * distinct < total)}
    else:
        summary = [0.0, 0.0, 0.0, 0.0]
        bands = {"above_mean": [], "at_mean": [],
                 "below_mean": []}
    return {
        "forward": forward,
        "backward": backward,
        "combined": combined,
        "mattr": mattr,
        "mattr_pair": mattr_pair,
        "hdd": hdd,
        "aggregate": aggregate,
        "summary": summary,
        "bands": bands,
    }


def top_shares(ids):
    freq = frequencies(ids)
    total = len(ids)
    if not total:
        return [0.0, 0.0, 0.0]
    desc = sorted(freq.values(), reverse=True)
    return [rounded(sum(desc[:min(k, len(desc))]) / total)
            for k in (1, 5, 10)]


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(
            r"closure_report identifier-mtld",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-mtld", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_mtld_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_mtld_maximum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MAX_FREQUENCY) == EXPECTED_MAX_SORTED


def test_closure_report_identifier_mtld_minimum_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(
        ids, EXPECTED_MIN_FREQUENCY) == EXPECTED_MIN_SORTED


def test_closure_report_identifier_mtld_forward_exact():
    profile = mtld_profile(identifier_stream())
    assert profile["forward"] == EXPECTED_MTLD_FORWARD
    assert len(EXPECTED_MTLD_FORWARD) == 11


def test_closure_report_identifier_mtld_backward_exact():
    profile = mtld_profile(identifier_stream())
    assert profile["backward"] == EXPECTED_MTLD_BACKWARD
    assert len(EXPECTED_MTLD_BACKWARD) == 11


def test_closure_report_identifier_mtld_combined_exact():
    profile = mtld_profile(identifier_stream())
    assert profile["combined"] == EXPECTED_MTLD_COMBINED
    assert len(EXPECTED_MTLD_COMBINED) == 3


def test_closure_report_identifier_mtld_factor_sums():
    for direction in (EXPECTED_MTLD_FORWARD,
                      EXPECTED_MTLD_BACKWARD):
        count, lengths = direction[0], direction[1]
        assert count == len(lengths)
        assert sum(lengths) + direction[5] == EXPECTED_TOTAL
        if lengths:
            assert abs(direction[2]
                       - sum(lengths) / count) < 1e-9
            assert direction[3] == float(min(lengths))
            assert direction[4] == float(max(lengths))
        assert abs(direction[9]
                   - (count + direction[8])) < 1e-9
        assert abs(direction[10]
                   - EXPECTED_TOTAL / direction[9]) < 1e-6
        assert direction[10] > 0.0


def test_closure_report_identifier_mtld_mattr_exact():
    profile = mtld_profile(identifier_stream())
    assert profile["mattr"] == EXPECTED_MATTR
    assert [row[0] for row in EXPECTED_MATTR] == [
        10, 25, 50, 100]


def test_closure_report_identifier_mtld_mattr_pair_exact():
    profile = mtld_profile(identifier_stream())
    assert profile["mattr_pair"] == EXPECTED_MATTR_PAIR
    for w, count, mean, low, high, median in EXPECTED_MATTR:
        if count:
            assert count == EXPECTED_TOTAL - w + 1
            assert low <= median <= high
            assert low <= mean <= high
        else:
            assert (mean, low, high, median) == (
                0.0, 0.0, 0.0, 0.0)


def test_closure_report_identifier_mtld_hdd_exact():
    profile = mtld_profile(identifier_stream())
    assert profile["hdd"] == EXPECTED_HDD
    assert EXPECTED_HDD[0] == min(42, EXPECTED_TOTAL)
    assert abs(EXPECTED_HDD[2]
               - EXPECTED_HDD[1] / EXPECTED_HDD[0]) < 1e-9
    assert 0.0 < EXPECTED_HDD[2] <= 1.0


def test_closure_report_identifier_mtld_aggregate_exact():
    profile = mtld_profile(identifier_stream())
    assert profile["aggregate"] == EXPECTED_AGGREGATE


def test_closure_report_identifier_mtld_aggregate_ids():
    band_ids = []
    for count, band in EXPECTED_AGGREGATE[2]:
        assert count == len(band)
        assert band == sorted(band)
        band_ids += band
    assert len(band_ids) == EXPECTED_AGGREGATE[0]
    assert len(set(band_ids)) == len(band_ids)
    top_ids = [e[0] for e in EXPECTED_AGGREGATE[3]]
    bottom_ids = [e[0] for e in EXPECTED_AGGREGATE[4]]
    assert set(top_ids) <= set(band_ids)
    assert set(bottom_ids) <= set(band_ids)
    assert all(e[1] >= 3 for e in EXPECTED_AGGREGATE[3])
    assert all(e[1] >= 3 for e in EXPECTED_AGGREGATE[4])


def test_closure_report_identifier_mtld_aggregate_order():
    top_p = [e[2] for e in EXPECTED_AGGREGATE[3]]
    bottom_p = [e[2] for e in EXPECTED_AGGREGATE[4]]
    assert top_p == sorted(top_p, reverse=True)
    assert bottom_p == sorted(bottom_p)
    stats = EXPECTED_AGGREGATE[1]
    assert stats[2] <= stats[1] <= stats[3]
    assert stats[2] <= stats[0] <= stats[3]


def test_closure_report_identifier_mtld_summary_exact():
    profile = mtld_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_closure_report_identifier_mtld_bands_exact():
    profile = mtld_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v) for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_closure_report_identifier_mtld_shares_exact():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_closure_report_identifier_mtld_top10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_TOP10


def test_closure_report_identifier_mtld_bottom10_exact():
    ids = identifier_stream()
    freq = frequencies(ids)
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    expected = [(i + 1, ident, f) for i, (ident, f)
                in enumerate(ranked[:10])]
    assert expected == EXPECTED_BOTTOM10


def test_closure_report_identifier_mtld_distribution():
    ids = identifier_stream()
    freq = frequencies(ids)
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == (
        EXPECTED_TOTAL)


def test_closure_report_identifier_mtld_probes():
    empty = mtld_profile([])
    zero_dir = (0, [], 0.0, 0.0, 0.0, 0, 0, 0.0, 0.0,
                0.0, 0.0)
    assert empty["forward"] == zero_dir
    assert empty["backward"] == zero_dir
    assert empty["combined"] == (0.0, 0.0, 0.0)
    assert empty["mattr"] == [
        (10, 0, 0.0, 0.0, 0.0, 0.0),
        (25, 0, 0.0, 0.0, 0.0, 0.0),
        (50, 0, 0.0, 0.0, 0.0, 0.0),
        (100, 0, 0.0, 0.0, 0.0, 0.0)]
    assert empty["mattr_pair"] == (0.0, 0.0)
    assert empty["hdd"] == (0, 0.0, 0.0)
    assert empty["aggregate"] == (
        0, (0.0, 0.0, 0.0, 0.0),
        [(0, []), (0, []), (0, []), (0, [])], [], [])
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = mtld_profile(["a"])
    assert single["forward"] == (
        0, [], 0.0, 0.0, 0.0, 1, 1, 1.0, 0.0, 0.0, 0.0)
    assert single["hdd"] == (1, 1.0, 1.0)
    assert single["summary"] == [1.0, 1.0, 1.0, 0.0]
    trio = mtld_profile(["a", "b", "a"])
    assert trio["forward"] == (
        1, [3], 3.0, 3.0, 3.0, 0, 0, 0.0, 0.0, 1.0, 3.0)
    assert trio["backward"] == trio["forward"]
    assert trio["combined"] == (3.0, 0.0, 1.0)
    repeated = mtld_profile(["a"] * 10)
    assert repeated["forward"] == (
        5, [2, 2, 2, 2, 2], 2.0, 2.0, 2.0, 0, 0, 0.0,
        0.0, 5.0, 2.0)
    assert repeated["mattr"][0] == (
        10, 1, 0.1, 0.1, 0.1, 0.1)
    assert repeated["hdd"] == (10, 1.0, 0.1)
    assert repeated["aggregate"][0] == 1
    assert repeated["aggregate"][3] == [("a", 10, 1.0)]
    assert repeated["aggregate"][2][3] == (1, ["a"])


def test_closure_report_identifier_mtld_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
