"""Static parity contract (#5174): scripts/closure_report.py
identifier-turnover profile vs documented
identifier-turnover anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence, ordered by (lineno, col_offset) of the owning
node with collection order as tie-break; identifiers are
distinct case-sensitively, exactly as written; let
n = distinct count, N = total identifiers, f_i = frequency
of distinct identifier i, p_i = f_i/N (0.0 if N==0),
mean mu = N/n (0.0 if n==0), median is type-7 Q(0.5),
population std as usual). The occurrence sequence is split
into 4 contiguous quartile segments as evenly as possible
(segment sizes differ by at most 1, earlier segments get
the remainder). Per segment: occurrence count, distinct
count, distinct/occurrence ratio, sorted distinct list,
top-5 by segment frequency descending with identifier
ascending tie-break including frequency. Per unordered
segment pair: intersection size, union size, Jaccard
|A&B|/|A|B| (0.0 if union empty), Sorensen-Dice
2|A&B|/(|A|+|B|) (0.0 if both empty), Simpson overlap
|A&B|/min(|A|,|B|) (0.0 if min empty), Bray-Curtis
dissimilarity on segment frequency vectors over the union
(sum|a_i-b_i|/(sum a_i+sum b_i), 0.0 if denominator 0),
Morisita-Horn similarity on segment frequency vectors
(2*sum(a_i*b_i)/(((sum a_i^2)/A^2+(sum b_i^2)/B^2)*A*B),
0.0 if either segment empty), cosine similarity on
segment frequency vectors (0.0 if either norm 0). Also:
sorted identifiers present in all 4 segments and count,
sorted identifiers present in exactly 1 segment and count,
count present in exactly k segments for k=1..4, mean
pairwise Jaccard, mean pairwise Bray-Curtis, first-half
(segments 1-2) vs second-half (segments 3-4) Jaccard and
Bray-Curtis; summary [mu, median, population std];
counts and sorted lists with f_i > mu, f_i == mu,
f_i < mu (exact comparisons before rounding); total and
distinct identifiers, maximum/minimum frequency with
sorted lists at each, top-1/top-5/top-10 frequency shares
(sum of largest k frequencies / N, k capped at n; 0.0 if
N==0), top-10 ranked by frequency descending with
identifier ascending tie-break including frequency,
bottom-10 ranked by frequency ascending with identifier
ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-turnover`` anchors
in repo Markdown docs (exact set; no anchors invented).
Floats are rounded to 12 decimals; integer counts stay
exact. Stdlib only; target script is parsed as text,
never imported/executed.
"""
import ast
import hashlib
import itertools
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
EXPECTED_SEGMENTS = [(87,
  34,
  0.390804597701,
  ['COLUMN',
   'ValueError',
   'basename',
   'ceil',
   'dict',
   'float',
   'floor',
   'group',
   'high',
   'int',
   'len',
   'list',
   'low',
   'match',
   'math',
   'max',
   'ordered',
   'os',
   'path',
   'pct',
   'percentile',
   'rank',
   're',
   'read_closure',
   'search',
   'seed_label',
   'sorted',
   'str',
   'sum',
   'summarize',
   't',
   'thresholds',
   'v',
   'values'],
  [('values', 10),
   ('ordered', 8),
   ('path', 6),
   ('float', 5),
   ('low', 5)]),
 (86,
  41,
  0.476744186047,
  ['COLUMN',
   'DictReader',
   'ValueError',
   'append',
   'chunk',
   'csv',
   'digest',
   'digests',
   'encoding',
   'fail_mm',
   'fieldnames',
   'file_digest',
   'float',
   'format',
   'get',
   'handle',
   'hashlib',
   'header',
   'hexdigest',
   'int',
   'iter',
   'list',
   'md5',
   'newline',
   'open',
   'path',
   'paths',
   'print',
   'raw',
   'read',
   'reader',
   'report',
   'row',
   'sorted',
   'str',
   'strip',
   't',
   'thresholds',
   'update',
   'values',
   'warn_mm'],
  [('COLUMN', 5),
   ('path', 5),
   ('reader', 5),
   ('float', 4),
   ('handle', 4)]),
 (86,
  27,
  0.313953488372,
  ['abs',
   'basename',
   'count',
   'dict',
   'digest',
   'digests',
   'fail_mm',
   'file_digest',
   'int',
   'items',
   'line',
   'max',
   'os',
   'path',
   'paths',
   'print',
   'read_closure',
   'seed_label',
   'seen',
   'self_test',
   'stats',
   'str',
   'summarize',
   't',
   'thresholds',
   'values',
   'worst'],
  [('path', 12),
   ('stats', 12),
   ('worst', 6),
   ('digest', 4),
   ('print', 4)]),
 (86,
  47,
  0.546511627907,
  ['ArgumentParser',
   'OSError',
   'ValueError',
   '__doc__',
   '__file__',
   '__name__',
   'abspath',
   'action',
   'add_argument',
   'argparse',
   'args',
   'argv',
   'csv',
   'default',
   'default_paths',
   'description',
   'dirname',
   'exc',
   'exit',
   'fail_mm',
   'file',
   'float',
   'glob',
   'help',
   'here',
   'int',
   'join',
   'list',
   'main',
   'nargs',
   'os',
   'parse_args',
   'parser',
   'path',
   'paths',
   'pattern',
   'print',
   'report',
   'seed_label',
   'self_test',
   'sorted',
   'stats',
   'stderr',
   'str',
   'sys',
   'type',
   'warn_mm'],
  [('parser', 6),
   ('args', 5),
   ('add_argument', 4),
   ('os', 3),
   ('path', 3)])]
EXPECTED_PAIRS = [((1, 2),
  11,
  64,
  0.171875,
  0.293333333333,
  0.323529411765,
  0.71098265896,
  0.399633204872,
  0.40716396374),
 ((1, 3),
  13,
  48,
  0.270833333333,
  0.426229508197,
  0.481481481481,
  0.699421965318,
  0.34709454066,
  0.350430944609),
 ((1, 4),
  9,
  72,
  0.125,
  0.222222222222,
  0.264705882353,
  0.826589595376,
  0.16633991658,
  0.17251168544),
 ((2, 3),
  12,
  56,
  0.214285714286,
  0.352941176471,
  0.444444444444,
  0.651162790698,
  0.380434782609,
  0.401642717384),
 ((2, 4),
  13,
  75,
  0.173333333333,
  0.295454545455,
  0.317073170732,
  0.767441860465,
  0.25,
  0.250755866677),
 ((3, 4),
  10,
  64,
  0.15625,
  0.27027027027,
  0.37037037037,
  0.779069767442,
  0.32,
  0.347290578249)]
EXPECTED_PRESENCE = (['int', 'path', 'str'],
 3,
 ['ArgumentParser',
  'DictReader',
  'OSError',
  '__doc__',
  '__file__',
  '__name__',
  'abs',
  'abspath',
  'action',
  'add_argument',
  'append',
  'argparse',
  'args',
  'argv',
  'ceil',
  'chunk',
  'count',
  'default',
  'default_paths',
  'description',
  'dirname',
  'encoding',
  'exc',
  'exit',
  'fieldnames',
  'file',
  'floor',
  'format',
  'get',
  'glob',
  'group',
  'handle',
  'hashlib',
  'header',
  'help',
  'here',
  'hexdigest',
  'high',
  'items',
  'iter',
  'join',
  'len',
  'line',
  'low',
  'main',
  'match',
  'math',
  'md5',
  'nargs',
  'newline',
  'open',
  'ordered',
  'parse_args',
  'parser',
  'pattern',
  'pct',
  'percentile',
  'rank',
  'raw',
  're',
  'read',
  'reader',
  'row',
  'search',
  'seen',
  'stderr',
  'strip',
  'sum',
  'sys',
  'type',
  'update',
  'v',
  'worst'],
 73,
 [73, 14, 12, 3],
 0.185262896825,
 0.73911143971,
 0.254901960784,
 0.669565217391)
EXPECTED_SUMMARY = [3.382352941176, 2.0, 3.741772982411]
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


def ranked(ids):
    return sorted(frequencies(ids).items(),
                  key=lambda kv: (-kv[1], kv[0]))


def ranked_bottom(ids):
    return sorted(frequencies(ids).items(),
                  key=lambda kv: (kv[1], kv[0]))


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


def segments_of(ids):
    total = len(ids)
    base, remainder = divmod(total, 4)
    sizes = [base + 1 if i < remainder else base
             for i in range(4)]
    segments = []
    start = 0
    for size in sizes:
        segments.append(ids[start:start + size])
        start += size
    return segments


def segment_profile(segment):
    freq = frequencies(segment)
    top5 = sorted(freq.items(),
                  key=lambda kv: (-kv[1], kv[0]))[:5]
    ratio = len(freq) / len(segment) if segment else 0.0
    return (len(segment), len(freq), rounded(ratio),
            sorted(freq), top5)


def pair_raw(left, right):
    left_freq = frequencies(left)
    right_freq = frequencies(right)
    left_set = set(left_freq)
    right_set = set(right_freq)
    inter = len(left_set & right_set)
    union = len(left_set | right_set)
    jaccard = inter / union if union else 0.0
    dice = (2 * inter / (len(left_set) + len(right_set))
            if left_set or right_set else 0.0)
    smaller = min(len(left_set), len(right_set))
    simpson = inter / smaller if smaller else 0.0
    keys = left_set | right_set
    denom = len(left) + len(right)
    bray = (sum(abs(left_freq.get(k, 0)
                    - right_freq.get(k, 0)) for k in keys)
            / denom if denom else 0.0)
    if not left or not right:
        morisita = 0.0
    else:
        left_sq = sum(f * f for f in left_freq.values())
        right_sq = sum(f * f for f in right_freq.values())
        dot = sum(left_freq.get(k, 0) * right_freq.get(k, 0)
                  for k in keys)
        morisita = (2 * dot
                    / ((left_sq / len(left) ** 2
                        + right_sq / len(right) ** 2)
                       * len(left) * len(right)))
    left_norm = math.sqrt(
        sum(f * f for f in left_freq.values()))
    right_norm = math.sqrt(
        sum(f * f for f in right_freq.values()))
    if not left_norm or not right_norm:
        cosine = 0.0
    else:
        dot = sum(left_freq.get(k, 0) * right_freq.get(k, 0)
                  for k in keys)
        cosine = dot / (left_norm * right_norm)
    return (inter, union, jaccard, dice, simpson, bray,
            morisita, cosine)


def pair_profile(left, right):
    raw = pair_raw(left, right)
    return raw[:2] + tuple(rounded(v) for v in raw[2:])


def turnover_profile(ids):
    segments = segments_of(ids)
    seg_profiles = [segment_profile(s) for s in segments]
    pairs = []
    for i, j in itertools.combinations(range(4), 2):
        pairs.append(((i + 1, j + 1),)
                     + pair_profile(segments[i],
                                    segments[j]))
    presence = Counter()
    for segment in segments:
        for ident in set(segment):
            presence[ident] += 1
    all_four = sorted(x for x, c in presence.items()
                      if c == 4)
    exactly_one = sorted(x for x, c in presence.items()
                         if c == 1)
    exact_counts = [sum(1 for c in presence.values()
                        if c == k) for k in range(1, 5)]
    raw_pairs = [pair_raw(segments[i], segments[j])
                 for i, j in itertools.combinations(range(4), 2)]
    mean_jaccard = sum(p[2] for p in raw_pairs) / 6
    mean_bray = sum(p[5] for p in raw_pairs) / 6
    half = pair_profile(segments[0] + segments[1],
                        segments[2] + segments[3])
    presence_profile = (
        all_four, len(all_four), exactly_one,
        len(exactly_one), exact_counts,
        rounded(mean_jaccard), rounded(mean_bray),
        half[2], half[5])
    return seg_profiles, pairs, presence_profile


def profile(ids):
    freq = frequencies(ids)
    n = len(freq)
    total = len(ids)
    band_keys = ["above_mean", "at_mean", "below_mean"]
    if n == 0 or total == 0:
        return {"summary": [0.0, 0.0, 0.0],
                "bands": {k: [] for k in band_keys}}
    vals = list(freq.values())
    mu = total / n
    med = median_of(vals)
    var = sum((f - mu) ** 2 for f in vals) / n
    std = math.sqrt(var)
    bands = {
        "above_mean": sorted(
            x for x, f in freq.items() if f * n > total),
        "at_mean": sorted(
            x for x, f in freq.items() if f * n == total),
        "below_mean": sorted(
            x for x, f in freq.items() if f * n < total),
    }
    return {"summary": [mu, med, std], "bands": bands}


def rounded_profile(ids):
    p = profile(ids)
    return {
        "summary": [rounded(v) for v in p["summary"]],
        "bands": p["bands"],
    }


def top_shares(ids):
    freq = frequencies(ids)
    if not ids or not freq:
        return [0.0, 0.0, 0.0]
    desc = sorted(freq.values(), reverse=True)
    return [sum(desc[:min(k, len(freq))]) / len(ids)
            for k in (1, 5, 10)]


def top10(ids):
    return [(r + 1, ident, f)
            for r, (ident, f) in enumerate(ranked(ids)[:10])]


def bottom10(ids):
    return [(r + 1, ident, f)
            for r, (ident, f)
            in enumerate(ranked_bottom(ids)[:10])]


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"closure_report identifier-turnover",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-turnover", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_turnover_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_closure_report_identifier_turnover_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_closure_report_identifier_turnover_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_closure_report_identifier_turnover_segments_exact():
    seg_profiles, _, _ = turnover_profile(identifier_stream())
    assert seg_profiles == EXPECTED_SEGMENTS
    assert len(EXPECTED_SEGMENTS) == 4
    sizes = [s[0] for s in EXPECTED_SEGMENTS]
    assert sum(sizes) == EXPECTED_TOTAL
    assert max(sizes) - min(sizes) <= 1
    assert sizes == sorted(sizes, reverse=True)


def test_closure_report_identifier_turnover_segment_contents():
    for occ, distinct, ratio, idents, top5 \
            in EXPECTED_SEGMENTS:
        assert distinct == len(idents)
        assert idents == sorted(idents)
        assert len(set(idents)) == distinct
        assert ratio == rounded(
            distinct / occ if occ else 0.0)
        assert len(top5) == min(5, distinct)
        assert top5 == sorted(top5,
                              key=lambda kv: (-kv[1], kv[0]))
        assert all(ident in idents for ident, _ in top5)


def test_closure_report_identifier_turnover_pairs_exact():
    _, pairs, _ = turnover_profile(identifier_stream())
    assert pairs == EXPECTED_PAIRS
    assert [p[0] for p in EXPECTED_PAIRS] == [
        (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]


def test_closure_report_identifier_turnover_pair_identities():
    seg_sets = [set(s[3]) for s in EXPECTED_SEGMENTS]
    for pair in EXPECTED_PAIRS:
        (i, j), inter, union = pair[0], pair[1], pair[2]
        assert inter == len(seg_sets[i - 1] & seg_sets[j - 1])
        assert union == len(seg_sets[i - 1] | seg_sets[j - 1])
        jaccard, dice, simpson = pair[3], pair[4], pair[5]
        bray, morisita, cosine = pair[6], pair[7], pair[8]
        assert 0.0 <= jaccard <= 1.0
        assert 0.0 <= dice <= 1.0
        assert 0.0 <= simpson <= 1.0
        assert 0.0 <= bray <= 1.0
        assert 0.0 <= morisita <= 1.0 + 1e-9
        assert 0.0 <= cosine <= 1.0 + 1e-9
        if union:
            assert abs(jaccard - inter / union) < 1e-9
        assert simpson >= jaccard - 1e-9


def test_closure_report_identifier_turnover_presence_exact():
    _, _, presence = turnover_profile(identifier_stream())
    assert presence == EXPECTED_PRESENCE


def test_closure_report_identifier_turnover_presence_identities():
    (all_four, all_count, exactly_one, one_count,
     exact_counts, mean_jaccard, mean_bray,
     half_jaccard, half_bray) = EXPECTED_PRESENCE
    assert all_count == len(all_four)
    assert one_count == len(exactly_one)
    assert all_four == sorted(all_four)
    assert exactly_one == sorted(exactly_one)
    assert exact_counts[0] == one_count
    assert exact_counts[3] == all_count
    assert sum(exact_counts) == EXPECTED_DISTINCT
    seg_sets = [set(s[3]) for s in EXPECTED_SEGMENTS]
    assert set(all_four) == set.intersection(*seg_sets)
    counts = Counter()
    for seg_set in seg_sets:
        counts.update(seg_set)
    assert exactly_one == sorted(
        x for x, c in counts.items() if c == 1)
    assert [sum(1 for c in counts.values() if c == k)
            for k in range(1, 5)] == exact_counts
    for value in (mean_jaccard, mean_bray,
                  half_jaccard, half_bray):
        assert 0.0 <= value <= 1.0


def test_closure_report_identifier_turnover_summary_exact():
    p = rounded_profile(identifier_stream())
    assert p["summary"] == EXPECTED_SUMMARY
    mu, med, std = EXPECTED_SUMMARY
    assert mu == round(EXPECTED_TOTAL / EXPECTED_DISTINCT, 12)
    assert EXPECTED_MIN_FREQUENCY <= med \
        <= EXPECTED_MAX_FREQUENCY
    assert std >= 0.0


def test_closure_report_identifier_turnover_bands_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in EXPECTED_BANDS.items()} \
        == EXPECTED_BAND_COUNTS
    keys = ["above_mean", "at_mean", "below_mean"]
    assert list(EXPECTED_BANDS) == keys
    flat = [x for k in keys for x in EXPECTED_BANDS[k]]
    assert len(flat) == EXPECTED_DISTINCT
    assert len(set(flat)) == EXPECTED_DISTINCT
    freq = frequencies(identifier_stream())
    for x in EXPECTED_BANDS["above_mean"]:
        assert freq[x] * EXPECTED_DISTINCT > EXPECTED_TOTAL
    for x in EXPECTED_BANDS["at_mean"]:
        assert freq[x] * EXPECTED_DISTINCT == EXPECTED_TOTAL
    for x in EXPECTED_BANDS["below_mean"]:
        assert freq[x] * EXPECTED_DISTINCT < EXPECTED_TOTAL


def test_closure_report_identifier_turnover_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_closure_report_identifier_turnover_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_closure_report_identifier_turnover_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] \
        == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_closure_report_identifier_turnover_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_closure_report_identifier_turnover_probes():
    # One identifier per segment: a, b, a, c.
    seg_profiles, pairs, presence = turnover_profile(
        ["a", "b", "a", "c"])
    assert seg_profiles == [
        (1, 1, 1.0, ["a"], [("a", 1)]),
        (1, 1, 1.0, ["b"], [("b", 1)]),
        (1, 1, 1.0, ["a"], [("a", 1)]),
        (1, 1, 1.0, ["c"], [("c", 1)])]
    zero = (0, 2, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0)
    assert pairs == [
        ((1, 2),) + zero,
        ((1, 3), 1, 1, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0),
        ((1, 4),) + zero,
        ((2, 3),) + zero,
        ((2, 4),) + zero,
        ((3, 4),) + zero]
    assert presence == (
        [], 0, ["b", "c"], 2, [2, 1, 0, 0],
        0.166666666667, 0.833333333333,
        0.333333333333, 0.5)
    # Identical segments: every similarity is 1.0.
    seg_profiles, pairs, presence = turnover_profile(
        ["a", "b"] * 4)
    assert all(s == (2, 2, 1.0, ["a", "b"],
                     [("a", 1), ("b", 1)])
               for s in seg_profiles)
    assert all(p[1:] == (2, 2, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0)
               for p in pairs)
    assert presence == (
        ["a", "b"], 2, [], 0, [0, 0, 0, 2],
        1.0, 0.0, 1.0, 0.0)
    # Remainder goes to earlier segments.
    assert [len(s) for s in segments_of(list(range(10)))] \
        == [3, 3, 2, 2]
    assert [len(s) for s in segments_of(list(range(6)))] \
        == [2, 2, 1, 1]
    # Empty edge: every pinned float is 0.0.
    seg_profiles, pairs, presence = turnover_profile([])
    assert seg_profiles == [(0, 0, 0.0, [], [])] * 4
    assert all(p[1:] == (0, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
               for p in pairs)
    assert presence == ([], 0, [], 0, [0, 0, 0, 0],
                        0.0, 0.0, 0.0, 0.0)
    p = rounded_profile([])
    assert p["summary"] == [0.0, 0.0, 0.0]
    assert all(v == [] for v in p["bands"].values())
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Case sensitivity and mean bands.
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    p = rounded_profile(ids)
    assert p["summary"] == [1.75, 1.5, 0.829156197589]
    assert p["bands"] == {"above_mean": ["a", "c"],
                          "at_mean": [],
                          "below_mean": ["C", "b"]}


def test_closure_report_identifier_turnover_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
