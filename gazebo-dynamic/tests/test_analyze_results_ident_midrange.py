"""Static parity contract (#4933): scripts/analyze_results.py
identifier-midrange profile vs documented
identifier-midrange anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence; identifiers are distinct case-sensitively, exactly
as written; let n = distinct count, N = total identifiers,
f_i = frequency of distinct identifier i, mean mu = N/n
(0.0 if n==0), median is type-7 Q(0.5), population std as
usual; fmin = minimum f_i, fmax = maximum f_i (both 0 if
n==0), midrange M = (fmin+fmax)/2, range R = fmax-fmin,
half-range H = R/2; also M-mu, M-median, R/mu, M/mu, H/mu,
R/(fmax+fmin), M/(mu+median) (each ratio 0.0 if its
denominator is 0), mu-H, mu+H, M-H, M+H; counts and sorted
lists with f_i < M, f_i == M, f_i > M, and with
|f_i-M| <= H/2 vs |f_i-M| > H/2, exact comparisons before
rounding, empty lists if n==0):
total/distinct identifiers, maximum/minimum frequency with
sorted identifier lists at each, mu/median/population std,
fmin/fmax/M/R/H and derived values above, band counts and
sorted lists, top-1/top-5/top-10 frequency shares (sum of
largest k frequencies / N, k capped at n; 0.0 if N==0),
top-10 identifiers ranked by frequency descending with
identifier ascending tie-break including frequency,
bottom-10 identifiers ranked by frequency ascending with
identifier ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-midrange`` anchors in
repo Markdown docs (exact empty set; no occurrence).
Floats and top shares are rounded to 12 decimals. Stdlib
only; target script is parsed as text, never
imported/executed.
"""
import ast
import hashlib
import math
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "analyze_results.py"

EXPECTED_TOTAL = 1166
EXPECTED_DISTINCT = 185
EXPECTED_MAX_FREQUENCY = 104
EXPECTED_MAX_SORTED = ['report']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['Iterable', 'JSONDecodeError', 'SystemExit', 'ValueError', '__file__', 'absolute', 'all', 'asdict', 'colno', 'dataclass', 'description', 'dumps', 'encoding', 'expanduser', 'extend', 'file', 'glob_module', 'hashlib', 'hexdigest', 'indent', 'isfinite', 'lineno', 'ljust', 'loads', 'lower', 'math', 'max', 'msg', 'nargs', 'parse_args', 'property', 'range', 'read_bytes', 'read_text', 'rstrip', 'search', 'setattr', 'setdefault', 'sha256', 'stderr', 'strict_warnings', 'sys', 'values']
EXPECTED_MEAN = 6.302702702703
EXPECTED_MEDIAN = 3.0
EXPECTED_STD = 10.247491096677
EXPECTED_MIDRANGE = 52.5
EXPECTED_RANGE = 103
EXPECTED_HALF_RANGE = 51.5
EXPECTED_DERIVED = [46.197297297297, 49.5, 16.342195540309, 8.329759862779, 8.171097770154, 0.980952380952, 5.6435212086, -45.197297297297, 57.802702702703, 1.0, 104.0]
EXPECTED_BANDS = {'below_midrange': ['ArgumentParser',
                    'EVENT_FIELDS',
                    'EXPECTED_COLORS',
                    'FINAL_FIELDS',
                    'FINAL_KEY_RE',
                    'FileReport',
                    'IGNORECASE',
                    'Iterable',
                    'JSONDecodeError',
                    'OSError',
                    'Optional',
                    'Path',
                    'REQUIRED_FIELDS',
                    'SEED_RE',
                    'Sequence',
                    'SystemExit',
                    'ValueError',
                    '__file__',
                    '__name__',
                    'absolute',
                    'action',
                    'add',
                    'add_argument',
                    'aggregate',
                    'all',
                    'analyze_file',
                    'any',
                    'append',
                    'argparse',
                    'args',
                    'argv',
                    'asdict',
                    'belt',
                    'bool',
                    'build_parser',
                    'by_seed',
                    'c',
                    'candidates',
                    'cell',
                    'cells',
                    'colno',
                    'color',
                    'compile',
                    'correct',
                    'counts',
                    'cube',
                    'cube_index',
                    'cubes',
                    'cwd',
                    'data',
                    'dataclass',
                    'default_factory',
                    'deficient',
                    'description',
                    'dict',
                    'digest',
                    'directory',
                    'discover_inputs',
                    'dumps',
                    'duplicate_of',
                    'encoding',
                    'entry',
                    'enumerate',
                    'error',
                    'errors',
                    'event',
                    'event_colors',
                    'events',
                    'exc',
                    'expanduser',
                    'expected_color',
                    'extend',
                    'field',
                    'file',
                    'filename_seed',
                    'final',
                    'final_entries',
                    'final_in_correct_box',
                    'float',
                    'fmt',
                    'found',
                    'get',
                    'glob',
                    'glob_module',
                    'group',
                    'hashlib',
                    'headers',
                    'help',
                    'hexdigest',
                    'i',
                    'in_box',
                    'indent',
                    'index',
                    'inputs',
                    'int',
                    'is_dir',
                    'is_file',
                    'is_int',
                    'is_number',
                    'isfinite',
                    'isinstance',
                    'item',
                    'items',
                    'join',
                    'json',
                    'key',
                    'key_color',
                    'label',
                    'len',
                    'line',
                    'lineno',
                    'lines',
                    'list',
                    'ljust',
                    'loads',
                    'lower',
                    'main',
                    'mark_duplicates',
                    'match',
                    'matches',
                    'math',
                    'max',
                    'message',
                    'msg',
                    'name',
                    'names',
                    'nargs',
                    'object',
                    'p',
                    'parent',
                    'parse_args',
                    'parse_filename_seed',
                    'parser',
                    'path',
                    'paths',
                    'payload',
                    'pos',
                    'print',
                    'property',
                    'r',
                    'range',
                    're',
                    'read_bytes',
                    'read_text',
                    'render_text',
                    'reports',
                    'resolve',
                    'resolved',
                    'row',
                    'rows',
                    'rstrip',
                    'script_dir',
                    'search',
                    'seed',
                    'seen',
                    'seen_cubes',
                    'seen_final',
                    'self',
                    'set',
                    'setattr',
                    'setdefault',
                    'sha256',
                    'sim_time',
                    'sorted',
                    'status',
                    'stderr',
                    'str',
                    'strict_warnings',
                    'sum',
                    'summary',
                    'sys',
                    'total_counted',
                    'type',
                    'unique',
                    'v',
                    'valid',
                    'value',
                    'values',
                    'verified',
                    'verified_percent',
                    'w',
                    'warn',
                    'warnings',
                    'widths'],
 'at_midrange': [],
 'above_midrange': ['report'],
 'within_half_half_range': ['cubes', 'error', 'name', 'path', 'r', 'value'],
 'beyond_half_half_range': ['ArgumentParser',
                            'EVENT_FIELDS',
                            'EXPECTED_COLORS',
                            'FINAL_FIELDS',
                            'FINAL_KEY_RE',
                            'FileReport',
                            'IGNORECASE',
                            'Iterable',
                            'JSONDecodeError',
                            'OSError',
                            'Optional',
                            'Path',
                            'REQUIRED_FIELDS',
                            'SEED_RE',
                            'Sequence',
                            'SystemExit',
                            'ValueError',
                            '__file__',
                            '__name__',
                            'absolute',
                            'action',
                            'add',
                            'add_argument',
                            'aggregate',
                            'all',
                            'analyze_file',
                            'any',
                            'append',
                            'argparse',
                            'args',
                            'argv',
                            'asdict',
                            'belt',
                            'bool',
                            'build_parser',
                            'by_seed',
                            'c',
                            'candidates',
                            'cell',
                            'cells',
                            'colno',
                            'color',
                            'compile',
                            'correct',
                            'counts',
                            'cube',
                            'cube_index',
                            'cwd',
                            'data',
                            'dataclass',
                            'default_factory',
                            'deficient',
                            'description',
                            'dict',
                            'digest',
                            'directory',
                            'discover_inputs',
                            'dumps',
                            'duplicate_of',
                            'encoding',
                            'entry',
                            'enumerate',
                            'errors',
                            'event',
                            'event_colors',
                            'events',
                            'exc',
                            'expanduser',
                            'expected_color',
                            'extend',
                            'field',
                            'file',
                            'filename_seed',
                            'final',
                            'final_entries',
                            'final_in_correct_box',
                            'float',
                            'fmt',
                            'found',
                            'get',
                            'glob',
                            'glob_module',
                            'group',
                            'hashlib',
                            'headers',
                            'help',
                            'hexdigest',
                            'i',
                            'in_box',
                            'indent',
                            'index',
                            'inputs',
                            'int',
                            'is_dir',
                            'is_file',
                            'is_int',
                            'is_number',
                            'isfinite',
                            'isinstance',
                            'item',
                            'items',
                            'join',
                            'json',
                            'key',
                            'key_color',
                            'label',
                            'len',
                            'line',
                            'lineno',
                            'lines',
                            'list',
                            'ljust',
                            'loads',
                            'lower',
                            'main',
                            'mark_duplicates',
                            'match',
                            'matches',
                            'math',
                            'max',
                            'message',
                            'msg',
                            'names',
                            'nargs',
                            'object',
                            'p',
                            'parent',
                            'parse_args',
                            'parse_filename_seed',
                            'parser',
                            'paths',
                            'payload',
                            'pos',
                            'print',
                            'property',
                            'range',
                            're',
                            'read_bytes',
                            'read_text',
                            'render_text',
                            'report',
                            'reports',
                            'resolve',
                            'resolved',
                            'row',
                            'rows',
                            'rstrip',
                            'script_dir',
                            'search',
                            'seed',
                            'seen',
                            'seen_cubes',
                            'seen_final',
                            'self',
                            'set',
                            'setattr',
                            'setdefault',
                            'sha256',
                            'sim_time',
                            'sorted',
                            'status',
                            'stderr',
                            'str',
                            'strict_warnings',
                            'sum',
                            'summary',
                            'sys',
                            'total_counted',
                            'type',
                            'unique',
                            'v',
                            'valid',
                            'values',
                            'verified',
                            'verified_percent',
                            'w',
                            'warn',
                            'warnings',
                            'widths']}
EXPECTED_BAND_COUNTS = {'below_midrange': 184, 'at_midrange': 0, 'above_midrange': 1, 'within_half_half_range': 6, 'beyond_half_half_range': 179}
EXPECTED_TOP_SHARES = [0.089193825043, 0.210977701544, 0.324185248714]
EXPECTED_TOP10 = [(1, 'report', 104), (2, 'error', 44), (3, 'name', 36), (4, 'r', 32), (5, 'cubes', 30), (6, 'path', 30), (7, 'value', 30), (8, 'data', 26), (9, 'color', 23), (10, 'get', 23)]
EXPECTED_BOTTOM10 = [(1, 'Iterable', 1), (2, 'JSONDecodeError', 1), (3, 'SystemExit', 1), (4, 'ValueError', 1), (5, '__file__', 1), (6, 'absolute', 1), (7, 'all', 1), (8, 'asdict', 1), (9, 'colno', 1), (10, 'dataclass', 1)]
EXPECTED_FREQUENCY_OF_FREQUENCIES = {1: 43, 2: 37, 3: 25, 4: 17, 5: 11, 6: 9, 7: 5, 8: 3, 9: 2, 10: 2, 11: 3, 12: 3, 13: 2, 14: 2, 15: 2, 16: 1, 17: 2, 18: 2, 19: 1, 21: 2, 22: 1, 23: 2, 26: 1, 30: 3, 32: 1, 36: 1, 44: 1, 104: 1}
EXPECTED_FIRST = 'REQUIRED_FIELDS'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = "ffe1ff6bcb67ed7dbe34173e84f14ecdc1c2c349cee5aae2abdea78f879c3259"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0


def identifier_stream():
    tree = ast.parse(SCRIPT.read_text())
    out = []

    def walk(node):
        if isinstance(node, ast.Name):
            out.append(node.id)
        elif isinstance(node, ast.arg):
            out.append(node.arg)
        elif isinstance(node, (ast.FunctionDef,
                               ast.AsyncFunctionDef,
                               ast.ClassDef)):
            out.append(node.name)
        elif isinstance(node, ast.Attribute):
            out.append(node.attr)
        elif isinstance(node, ast.keyword) and node.arg is not None:
            out.append(node.arg)
        for child in ast.iter_child_nodes(node):
            walk(child)

    walk(tree)
    return out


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


def profile(ids):
    freq = frequencies(ids)
    n = len(freq)
    total = len(ids)
    band_keys = ["below_midrange", "at_midrange",
                 "above_midrange", "within_half_half_range",
                 "beyond_half_half_range"]
    if n == 0:
        return {
            "mean": 0.0, "median": 0.0, "std": 0.0,
            "fmin": 0, "fmax": 0, "midrange": 0.0,
            "range": 0.0, "half_range": 0.0,
            "derived": [0.0] * 11,
            "bands": {k: [] for k in band_keys},
        }
    vals = list(freq.values())
    mu = total / n
    med = median_of(vals)
    var = sum((f - mu) ** 2 for f in vals) / n
    fmin = min(vals)
    fmax = max(vals)
    mid = (fmin + fmax) / 2
    rng = fmax - fmin
    half = rng / 2
    derived = [
        mid - mu, mid - med,
        rng / mu if mu != 0 else 0.0,
        mid / mu if mu != 0 else 0.0,
        half / mu if mu != 0 else 0.0,
        rng / (fmax + fmin) if (fmax + fmin) != 0 else 0.0,
        mid / (mu + med) if (mu + med) != 0 else 0.0,
        mu - half, mu + half, mid - half, mid + half,
    ]
    bands = {
        "below_midrange": sorted(
            x for x, f in freq.items() if f < mid),
        "at_midrange": sorted(
            x for x, f in freq.items() if f == mid),
        "above_midrange": sorted(
            x for x, f in freq.items() if f > mid),
        "within_half_half_range": sorted(
            x for x, f in freq.items()
            if abs(f - mid) <= half / 2),
        "beyond_half_half_range": sorted(
            x for x, f in freq.items()
            if abs(f - mid) > half / 2),
    }
    return {
        "mean": mu, "median": med, "std": math.sqrt(var),
        "fmin": fmin, "fmax": fmax, "midrange": mid,
        "range": rng, "half_range": half,
        "derived": derived, "bands": bands,
    }


def rounded_profile(ids):
    p = profile(ids)
    return {
        "mean": round(p["mean"], 12),
        "median": round(p["median"], 12),
        "std": round(p["std"], 12),
        "fmin": p["fmin"], "fmax": p["fmax"],
        "midrange": round(p["midrange"], 12),
        "range": round(p["range"], 12),
        "half_range": round(p["half_range"], 12),
        "derived": [round(v, 12) for v in p["derived"]],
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
        out += re.findall(r"analyze_results identifier-midrange",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-midrange", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_midrange_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_analyze_results_identifier_midrange_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_analyze_results_identifier_midrange_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_analyze_results_identifier_midrange_central_exact():
    p = rounded_profile(identifier_stream())
    assert p["mean"] == EXPECTED_MEAN
    assert p["median"] == EXPECTED_MEDIAN
    assert p["std"] == EXPECTED_STD
    assert p["fmin"] == EXPECTED_MIN_FREQUENCY
    assert p["fmax"] == EXPECTED_MAX_FREQUENCY


def test_analyze_results_identifier_midrange_core_exact():
    p = rounded_profile(identifier_stream())
    assert p["midrange"] == EXPECTED_MIDRANGE
    assert p["range"] == EXPECTED_RANGE
    assert p["half_range"] == EXPECTED_HALF_RANGE
    assert EXPECTED_MIDRANGE == round(
        (EXPECTED_MIN_FREQUENCY
         + EXPECTED_MAX_FREQUENCY) / 2, 12)


def test_analyze_results_identifier_midrange_derived_exact():
    p = rounded_profile(identifier_stream())
    assert p["derived"] == EXPECTED_DERIVED
    assert len(EXPECTED_DERIVED) == 11


def test_analyze_results_identifier_midrange_bands_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"]["below_midrange"] \
        == EXPECTED_BANDS["below_midrange"]
    assert p["bands"]["at_midrange"] \
        == EXPECTED_BANDS["at_midrange"]
    assert p["bands"]["above_midrange"] \
        == EXPECTED_BANDS["above_midrange"]


def test_analyze_results_identifier_midrange_half_bands_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"]["within_half_half_range"] \
        == EXPECTED_BANDS["within_half_half_range"]
    assert p["bands"]["beyond_half_half_range"] \
        == EXPECTED_BANDS["beyond_half_half_range"]
    assert p["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in EXPECTED_BANDS.items()} \
        == EXPECTED_BAND_COUNTS


def test_analyze_results_identifier_midrange_band_partition():
    keys = ["below_midrange", "at_midrange",
            "above_midrange"]
    assert list(EXPECTED_BANDS)[:3] == keys
    flat = [x for k in keys for x in EXPECTED_BANDS[k]]
    assert len(flat) == EXPECTED_DISTINCT
    assert len(set(flat)) == EXPECTED_DISTINCT
    for k in EXPECTED_BANDS:
        assert EXPECTED_BANDS[k] == sorted(EXPECTED_BANDS[k])
    assert set(flat) == set(frequencies(identifier_stream()))
    half = (EXPECTED_BANDS["within_half_half_range"]
            + EXPECTED_BANDS["beyond_half_half_range"])
    assert len(half) == EXPECTED_DISTINCT
    assert len(set(half)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_midrange_ordering_exact():
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MIDRANGE
    assert EXPECTED_MIDRANGE <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_RANGE >= 0.0
    assert EXPECTED_HALF_RANGE == round(
        EXPECTED_RANGE / 2, 12)
    assert EXPECTED_DERIVED[9] == round(
        EXPECTED_MIN_FREQUENCY, 12)
    assert EXPECTED_DERIVED[10] == round(
        EXPECTED_MAX_FREQUENCY, 12)


def test_analyze_results_identifier_midrange_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_analyze_results_identifier_midrange_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_analyze_results_identifier_midrange_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] \
        == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_analyze_results_identifier_midrange_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_analyze_results_identifier_midrange_probes():
    r = lambda x: round(x, 12)
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    p = rounded_profile(ids)
    assert p["mean"] == 1.75
    assert p["median"] == 1.5
    assert p["std"] == r(math.sqrt(0.6875))
    assert p["fmin"] == 1 and p["fmax"] == 3
    assert p["midrange"] == 2.0
    assert p["range"] == 2.0 and p["half_range"] == 1.0
    assert p["derived"] == [0.25, 0.5, r(8 / 7), r(8 / 7),
                            r(4 / 7), 0.5, r(8 / 13),
                            0.75, 2.75, 1.0, 3.0]
    assert p["bands"]["below_midrange"] == ["C", "b"]
    assert p["bands"]["at_midrange"] == ["a"]
    assert p["bands"]["above_midrange"] == ["c"]
    assert p["bands"]["within_half_half_range"] == ["a"]
    assert p["bands"]["beyond_half_half_range"] \
        == ["C", "b", "c"]
    # Frequencies 1,2,3,4,10 (N=20, n=5, mu=4, median=3).
    big = ["a"] + ["b"] * 2 + ["c"] * 3 + ["d"] * 4 + ["e"] * 10
    p = rounded_profile(big)
    assert p["mean"] == 4.0 and p["median"] == 3.0
    assert p["midrange"] == 5.5
    assert p["range"] == 9.0 and p["half_range"] == 4.5
    assert p["derived"] == [1.5, 2.5, 2.25, 1.375, 1.125,
                            r(9 / 11), r(11 / 14),
                            -0.5, 8.5, 1.0, 10.0]
    assert p["bands"]["below_midrange"] \
        == ["a", "b", "c", "d"]
    assert p["bands"]["at_midrange"] == []
    assert p["bands"]["above_midrange"] == ["e"]
    assert p["bands"]["within_half_half_range"] == ["d"]
    assert p["bands"]["beyond_half_half_range"] \
        == ["a", "b", "c", "e"]
    # Empty edge.
    p = rounded_profile([])
    assert p["mean"] == 0.0 and p["median"] == 0.0
    assert p["std"] == 0.0
    assert p["fmin"] == 0 and p["fmax"] == 0
    assert p["midrange"] == 0.0
    assert p["range"] == 0.0 and p["half_range"] == 0.0
    assert p["derived"] == [0.0] * 11
    assert all(v == [] for v in p["bands"].values())
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Single distinct identifier.
    p = rounded_profile(["a", "a"])
    assert p["midrange"] == 2.0
    assert p["range"] == 0.0 and p["half_range"] == 0.0
    assert p["bands"]["at_midrange"] == ["a"]
    assert p["bands"]["within_half_half_range"] == ["a"]
    assert p["bands"]["beyond_half_half_range"] == []


def test_analyze_results_identifier_midrange_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
