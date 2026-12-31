"""Static parity contract (#4963): scripts/analyze_results.py
identifier-mode profile vs documented
identifier-mode anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence; identifiers are distinct case-sensitively, exactly
as written; let n = distinct count, N = total identifiers,
f_i = frequency of distinct identifier i, mean mu = N/n
(0.0 if n==0), median is type-7 Q(0.5), population std as
usual; let c(v) = number of distinct identifiers with
f_i == v over observed frequencies v; modal values maximize
c(v), primary mode m is the smallest modal value (0 if
n==0), antimodal values minimize c(v), primary antimode a
is the smallest antimodal value (0 if n==0); also modal /
antimode counts c(m)/c(a), shares c(m)/n and c(a)/n (0.0 if
n==0), numbers of modal/antimodal values, sorted lists with
f_i == m and f_i == a, counts and sorted lists with f_i < m,
f_i == m, f_i > m, and m-mu, m-median, a-mu, m/a, m/mu,
a/mu, c(m)/c(a), (m-a)/mu, m/(mu+median), each ratio 0.0 if
its denominator is 0, exact comparisons before rounding,
empty lists if n==0): total/distinct identifiers,
maximum/minimum frequency with sorted identifier lists at
each, mu/median/population std, mode/antimode profile and
derived values above, top-1/top-5/top-10 frequency shares
(sum of largest k frequencies / N, k capped at n; 0.0 if
N==0), top-10 identifiers ranked by frequency descending
with identifier ascending tie-break including frequency,
bottom-10 identifiers ranked by frequency ascending with
identifier ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-mode`` anchors in repo
Markdown docs (exact set; no anchors invented).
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
EXPECTED_MIN_SORTED = ['Iterable',
 'JSONDecodeError',
 'SystemExit',
 'ValueError',
 '__file__',
 'absolute',
 'all',
 'asdict',
 'colno',
 'dataclass',
 'description',
 'dumps',
 'encoding',
 'expanduser',
 'extend',
 'file',
 'glob_module',
 'hashlib',
 'hexdigest',
 'indent',
 'isfinite',
 'lineno',
 'ljust',
 'loads',
 'lower',
 'math',
 'max',
 'msg',
 'nargs',
 'parse_args',
 'property',
 'range',
 'read_bytes',
 'read_text',
 'rstrip',
 'search',
 'setattr',
 'setdefault',
 'sha256',
 'stderr',
 'strict_warnings',
 'sys',
 'values']
EXPECTED_MEAN = 6.302702702703
EXPECTED_MEDIAN = 3.0
EXPECTED_STD = 10.247491096677
EXPECTED_MODAL_VALUES = [1]
EXPECTED_ANTIMODAL_VALUES = [16, 19, 22, 26, 32, 36, 44, 104]
EXPECTED_MODE = 1
EXPECTED_ANTIMODE = 16
EXPECTED_MODE_COUNT = 43
EXPECTED_ANTIMODE_COUNT = 1
EXPECTED_MODE_LIST = ['Iterable',
 'JSONDecodeError',
 'SystemExit',
 'ValueError',
 '__file__',
 'absolute',
 'all',
 'asdict',
 'colno',
 'dataclass',
 'description',
 'dumps',
 'encoding',
 'expanduser',
 'extend',
 'file',
 'glob_module',
 'hashlib',
 'hexdigest',
 'indent',
 'isfinite',
 'lineno',
 'ljust',
 'loads',
 'lower',
 'math',
 'max',
 'msg',
 'nargs',
 'parse_args',
 'property',
 'range',
 'read_bytes',
 'read_text',
 'rstrip',
 'search',
 'setattr',
 'setdefault',
 'sha256',
 'stderr',
 'strict_warnings',
 'sys',
 'values']
EXPECTED_ANTIMODE_LIST = ['counts']
EXPECTED_BANDS = {'below_mode': [],
 'at_mode': ['Iterable',
             'JSONDecodeError',
             'SystemExit',
             'ValueError',
             '__file__',
             'absolute',
             'all',
             'asdict',
             'colno',
             'dataclass',
             'description',
             'dumps',
             'encoding',
             'expanduser',
             'extend',
             'file',
             'glob_module',
             'hashlib',
             'hexdigest',
             'indent',
             'isfinite',
             'lineno',
             'ljust',
             'loads',
             'lower',
             'math',
             'max',
             'msg',
             'nargs',
             'parse_args',
             'property',
             'range',
             'read_bytes',
             'read_text',
             'rstrip',
             'search',
             'setattr',
             'setdefault',
             'sha256',
             'stderr',
             'strict_warnings',
             'sys',
             'values'],
 'above_mode': ['ArgumentParser',
                'EVENT_FIELDS',
                'EXPECTED_COLORS',
                'FINAL_FIELDS',
                'FINAL_KEY_RE',
                'FileReport',
                'IGNORECASE',
                'OSError',
                'Optional',
                'Path',
                'REQUIRED_FIELDS',
                'SEED_RE',
                'Sequence',
                '__name__',
                'action',
                'add',
                'add_argument',
                'aggregate',
                'analyze_file',
                'any',
                'append',
                'argparse',
                'args',
                'argv',
                'belt',
                'bool',
                'build_parser',
                'by_seed',
                'c',
                'candidates',
                'cell',
                'cells',
                'color',
                'compile',
                'correct',
                'counts',
                'cube',
                'cube_index',
                'cubes',
                'cwd',
                'data',
                'default_factory',
                'deficient',
                'dict',
                'digest',
                'directory',
                'discover_inputs',
                'duplicate_of',
                'entry',
                'enumerate',
                'error',
                'errors',
                'event',
                'event_colors',
                'events',
                'exc',
                'expected_color',
                'field',
                'filename_seed',
                'final',
                'final_entries',
                'final_in_correct_box',
                'float',
                'fmt',
                'found',
                'get',
                'glob',
                'group',
                'headers',
                'help',
                'i',
                'in_box',
                'index',
                'inputs',
                'int',
                'is_dir',
                'is_file',
                'is_int',
                'is_number',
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
                'lines',
                'list',
                'main',
                'mark_duplicates',
                'match',
                'matches',
                'message',
                'name',
                'names',
                'object',
                'p',
                'parent',
                'parse_filename_seed',
                'parser',
                'path',
                'paths',
                'payload',
                'pos',
                'print',
                'r',
                're',
                'render_text',
                'report',
                'reports',
                'resolve',
                'resolved',
                'row',
                'rows',
                'script_dir',
                'seed',
                'seen',
                'seen_cubes',
                'seen_final',
                'self',
                'set',
                'sim_time',
                'sorted',
                'status',
                'str',
                'sum',
                'summary',
                'total_counted',
                'type',
                'unique',
                'v',
                'valid',
                'value',
                'verified',
                'verified_percent',
                'w',
                'warn',
                'warnings',
                'widths']}
EXPECTED_BAND_COUNTS = {'below_mode': 0, 'at_mode': 43, 'above_mode': 142}
EXPECTED_DERIVED = [0.232432432432,
 0.005405405405,
 -5.302702702703,
 -2.0,
 9.697297297297,
 0.0625,
 0.158662092624,
 2.53859348199,
 43.0,
 -2.379931389365,
 0.107495642069]
EXPECTED_TOP_SHARES = [0.089193825043, 0.210977701544, 0.324185248714]
EXPECTED_TOP10 = [(1, 'report', 104),
 (2, 'error', 44),
 (3, 'name', 36),
 (4, 'r', 32),
 (5, 'cubes', 30),
 (6, 'path', 30),
 (7, 'value', 30),
 (8, 'data', 26),
 (9, 'color', 23),
 (10, 'get', 23)]
EXPECTED_BOTTOM10 = [(1, 'Iterable', 1),
 (2, 'JSONDecodeError', 1),
 (3, 'SystemExit', 1),
 (4, 'ValueError', 1),
 (5, '__file__', 1),
 (6, 'absolute', 1),
 (7, 'all', 1),
 (8, 'asdict', 1),
 (9, 'colno', 1),
 (10, 'dataclass', 1)]
EXPECTED_FREQUENCY_OF_FREQUENCIES = {1: 43,
 2: 37,
 3: 25,
 4: 17,
 5: 11,
 6: 9,
 7: 5,
 8: 3,
 9: 2,
 10: 2,
 11: 3,
 12: 3,
 13: 2,
 14: 2,
 15: 2,
 16: 1,
 17: 2,
 18: 2,
 19: 1,
 21: 2,
 22: 1,
 23: 2,
 26: 1,
 30: 3,
 32: 1,
 36: 1,
 44: 1,
 104: 1}
EXPECTED_FIRST = 'REQUIRED_FIELDS'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = (
    "ffe1ff6bcb67ed7dbe34173e84f14ecdc1c2c349cee5aae2abdea78f879c3259")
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
    band_keys = ["below_mode", "at_mode", "above_mode"]
    if n == 0:
        return {
            "mean": 0.0, "median": 0.0, "std": 0.0,
            "modal_values": [], "antimodal_values": [],
            "mode": 0, "antimode": 0,
            "mode_count": 0, "antimode_count": 0,
            "mode_list": [], "antimode_list": [],
            "bands": {k: [] for k in band_keys},
            "derived": [0.0] * 11,
        }
    vals = list(freq.values())
    mu = total / n
    med = median_of(vals)
    var = sum((f - mu) ** 2 for f in vals) / n
    fof = Counter(vals)
    cmax = max(fof.values())
    cmin = min(fof.values())
    modal = sorted(v for v, c in fof.items() if c == cmax)
    antimodal = sorted(v for v, c in fof.items() if c == cmin)
    m = modal[0]
    a = antimodal[0]
    cm = fof[m]
    ca = fof[a]
    derived = [
        cm / n, ca / n, m - mu, m - med, a - mu,
        m / a if a != 0 else 0.0,
        m / mu if mu != 0 else 0.0,
        a / mu if mu != 0 else 0.0,
        cm / ca if ca != 0 else 0.0,
        (m - a) / mu if mu != 0 else 0.0,
        m / (mu + med) if (mu + med) != 0 else 0.0,
    ]
    bands = {
        "below_mode": sorted(
            x for x, f in freq.items() if f < m),
        "at_mode": sorted(
            x for x, f in freq.items() if f == m),
        "above_mode": sorted(
            x for x, f in freq.items() if f > m),
    }
    return {
        "mean": mu, "median": med, "std": math.sqrt(var),
        "modal_values": modal, "antimodal_values": antimodal,
        "mode": m, "antimode": a,
        "mode_count": cm, "antimode_count": ca,
        "mode_list": bands["at_mode"],
        "antimode_list": sorted(
            x for x, f in freq.items() if f == a),
        "bands": bands, "derived": derived,
    }


def rounded_profile(ids):
    p = profile(ids)
    return {
        "mean": round(p["mean"], 12),
        "median": round(p["median"], 12),
        "std": round(p["std"], 12),
        "modal_values": p["modal_values"],
        "antimodal_values": p["antimodal_values"],
        "mode": p["mode"], "antimode": p["antimode"],
        "mode_count": p["mode_count"],
        "antimode_count": p["antimode_count"],
        "mode_list": p["mode_list"],
        "antimode_list": p["antimode_list"],
        "bands": p["bands"],
        "derived": [round(v, 12) for v in p["derived"]],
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
        out += re.findall(r"analyze_results identifier-mode",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-mode", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_mode_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_analyze_results_identifier_mode_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_analyze_results_identifier_mode_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_analyze_results_identifier_mode_central_exact():
    p = rounded_profile(identifier_stream())
    assert p["mean"] == EXPECTED_MEAN
    assert p["median"] == EXPECTED_MEDIAN
    assert p["std"] == EXPECTED_STD


def test_analyze_results_identifier_mode_core_exact():
    p = rounded_profile(identifier_stream())
    assert p["modal_values"] == EXPECTED_MODAL_VALUES
    assert p["antimodal_values"] == EXPECTED_ANTIMODAL_VALUES
    assert p["mode"] == EXPECTED_MODE
    assert p["antimode"] == EXPECTED_ANTIMODE
    assert p["mode_count"] == EXPECTED_MODE_COUNT
    assert p["antimode_count"] == EXPECTED_ANTIMODE_COUNT
    assert len(EXPECTED_MODAL_VALUES) >= 1
    assert len(EXPECTED_ANTIMODAL_VALUES) >= 1
    assert EXPECTED_MODE == min(EXPECTED_MODAL_VALUES)
    assert EXPECTED_ANTIMODE == min(EXPECTED_ANTIMODAL_VALUES)


def test_analyze_results_identifier_mode_derived_exact():
    p = rounded_profile(identifier_stream())
    assert p["derived"] == EXPECTED_DERIVED
    assert len(EXPECTED_DERIVED) == 11
    # derived[0]/[1] are modal/antimode shares c(m)/n, c(a)/n.
    assert EXPECTED_DERIVED[0] == round(
        EXPECTED_MODE_COUNT / EXPECTED_DISTINCT, 12)
    assert EXPECTED_DERIVED[1] == round(
        EXPECTED_ANTIMODE_COUNT / EXPECTED_DISTINCT, 12)


def test_analyze_results_identifier_mode_lists_exact():
    p = rounded_profile(identifier_stream())
    assert p["mode_list"] == EXPECTED_MODE_LIST
    assert p["antimode_list"] == EXPECTED_ANTIMODE_LIST
    assert len(EXPECTED_MODE_LIST) == EXPECTED_MODE_COUNT
    assert len(EXPECTED_ANTIMODE_LIST) \
        == EXPECTED_ANTIMODE_COUNT
    assert EXPECTED_MODE_LIST == sorted(EXPECTED_MODE_LIST)
    assert EXPECTED_ANTIMODE_LIST \
        == sorted(EXPECTED_ANTIMODE_LIST)


def test_analyze_results_identifier_mode_bands_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in EXPECTED_BANDS.items()} \
        == EXPECTED_BAND_COUNTS
    assert EXPECTED_BANDS["at_mode"] == EXPECTED_MODE_LIST


def test_analyze_results_identifier_mode_band_partition():
    keys = ["below_mode", "at_mode", "above_mode"]
    assert list(EXPECTED_BANDS) == keys
    flat = [x for k in keys for x in EXPECTED_BANDS[k]]
    assert len(flat) == EXPECTED_DISTINCT
    assert len(set(flat)) == EXPECTED_DISTINCT
    for k in EXPECTED_BANDS:
        assert EXPECTED_BANDS[k] == sorted(EXPECTED_BANDS[k])
    assert set(flat) == set(frequencies(identifier_stream()))


def test_analyze_results_identifier_mode_ordering_exact():
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MODE
    assert EXPECTED_MODE <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_ANTIMODE
    assert EXPECTED_ANTIMODE <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_MODE_COUNT >= EXPECTED_ANTIMODE_COUNT
    assert 0.0 < EXPECTED_DERIVED[0] <= 1.0
    assert 0.0 < EXPECTED_DERIVED[1] <= 1.0
    assert EXPECTED_DERIVED[0] >= EXPECTED_DERIVED[1]


def test_analyze_results_identifier_mode_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_analyze_results_identifier_mode_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_analyze_results_identifier_mode_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] \
        == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_analyze_results_identifier_mode_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL
    fof = EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert fof[EXPECTED_MODE] == EXPECTED_MODE_COUNT
    assert fof[EXPECTED_ANTIMODE] == EXPECTED_ANTIMODE_COUNT
    assert EXPECTED_MODE_COUNT == max(fof.values())
    assert EXPECTED_ANTIMODE_COUNT == min(fof.values())


def test_analyze_results_identifier_mode_probes():
    r = lambda x: round(x, 12)
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    p = rounded_profile(ids)
    assert p["mean"] == 1.75
    assert p["median"] == 1.5
    assert p["std"] == r(math.sqrt(0.6875))
    assert p["modal_values"] == [1]
    assert p["antimodal_values"] == [2, 3]
    assert p["mode"] == 1 and p["antimode"] == 2
    assert p["mode_count"] == 2 and p["antimode_count"] == 1
    assert p["mode_list"] == ["C", "b"]
    assert p["antimode_list"] == ["a"]
    assert p["bands"] == {"below_mode": [],
                          "at_mode": ["C", "b"],
                          "above_mode": ["a", "c"]}
    assert p["derived"] == [0.5, 0.25, -0.75, -0.5, 0.25,
                            0.5, r(4 / 7), r(8 / 7), 2.0,
                            r(-4 / 7), r(4 / 13)]
    # Frequencies 1,2,3,4,10 (N=20, n=5, mu=4, median=3):
    # every c(v) is 1, so all values are modal and antimodal.
    big = ["a"] + ["b"] * 2 + ["c"] * 3 + ["d"] * 4 + ["e"] * 10
    p = rounded_profile(big)
    assert p["mean"] == 4.0 and p["median"] == 3.0
    assert p["std"] == r(math.sqrt(10.0))
    assert p["modal_values"] == [1, 2, 3, 4, 10]
    assert p["antimodal_values"] == [1, 2, 3, 4, 10]
    assert p["mode"] == 1 and p["antimode"] == 1
    assert p["mode_count"] == 1 and p["antimode_count"] == 1
    assert p["mode_list"] == ["a"]
    assert p["antimode_list"] == ["a"]
    assert p["bands"] == {"below_mode": [],
                          "at_mode": ["a"],
                          "above_mode": ["b", "c", "d", "e"]}
    assert p["derived"] == [0.2, 0.2, -3.0, -2.0, -3.0,
                            1.0, 0.25, 0.25, 1.0, 0.0,
                            r(1 / 7)]
    # Empty edge.
    p = rounded_profile([])
    assert p["mean"] == 0.0 and p["median"] == 0.0
    assert p["std"] == 0.0
    assert p["modal_values"] == []
    assert p["antimodal_values"] == []
    assert p["mode"] == 0 and p["antimode"] == 0
    assert p["mode_count"] == 0 and p["antimode_count"] == 0
    assert p["mode_list"] == [] and p["antimode_list"] == []
    assert all(v == [] for v in p["bands"].values())
    assert p["derived"] == [0.0] * 11
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Single distinct identifier.
    p = rounded_profile(["a", "a"])
    assert p["modal_values"] == [2]
    assert p["antimodal_values"] == [2]
    assert p["mode"] == 2 and p["antimode"] == 2
    assert p["mode_count"] == 1 and p["antimode_count"] == 1
    assert p["bands"] == {"below_mode": [],
                          "at_mode": ["a"],
                          "above_mode": []}
    assert p["derived"] == [1.0, 1.0, 0.0, 0.0, 0.0,
                            1.0, 1.0, 1.0, 1.0, 0.0, 0.5]


def test_analyze_results_identifier_mode_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
