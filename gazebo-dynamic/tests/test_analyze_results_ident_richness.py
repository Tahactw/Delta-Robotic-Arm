"""Static parity contract (#5023): scripts/analyze_results.py
identifier-richness profile vs documented
identifier-richness anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence; identifiers are distinct case-sensitively, exactly
as written; let n = distinct count (S_obs), N = total
identifiers, f_i = frequency of distinct identifier i,
F_k = number of distinct identifiers with f_i == k,
mean mu = N/n (0.0 if n==0), median is type-7 Q(0.5),
population std as usual; richness estimators are
Chao1 = n + F_1^2/(2*F_2), using the bias-corrected form
when F_2==0, Chao1-BC = n + F_1*(F_1-1)/(2*(F_2+1)),
first-order jackknife = n + F_1*(N-1)/N, second-order
jackknife = n + F_1*(2*N-3)/N - F_2*(N-2)^2/(N*(N-1)),
Good-Turing coverage C = 1 - F_1/N, and ACE with rare
identifiers f_i<=10, S_rare, S_abund = n - S_rare,
N_rare = sum f_i over rare, C_ace = 1 - F_1/N_rare,
gamma2 = max(S_rare/C_ace * sum(k*(k-1)*F_k, k=1..10)
 / (N_rare*(N_rare-1)) - 1, 0) and
ACE = S_abund + S_rare/C_ace + F_1/C_ace*gamma2; each
estimator is 0.0 if its denominator is 0 or undefined
(N<=1 for jackknife2, N_rare<=1 or C_ace==0 for the
gamma2 term, C_ace==0 for ACE); also Chao1/n, Chao1-BC/n,
jackknife1/n, jackknife2/n, ACE/n, F_1/n, F_2/n and
(Chao1-n)/n, each ratio 0.0 if its denominator is 0;
counts and sorted identifier lists with f_i > mu,
f_i == mu and f_i < mu use exact comparisons before
rounding, empty lists if n==0): total/distinct
identifiers, maximum/minimum frequency with sorted
identifier lists at each, the 25 pinned values in the
order [Chao1, Chao1-BC, jackknife1, jackknife2, C, ACE,
S_rare, S_abund, N_rare, C_ace, gamma2, F_1, F_2, F_3,
mu, median, population std, Chao1/n, Chao1-BC/n,
jackknife1/n, jackknife2/n, ACE/n, F_1/n, F_2/n,
(Chao1-n)/n], mean-band counts and sorted lists,
top-1/top-5/top-10 frequency shares (sum of largest k
frequencies / N, k capped at n; 0.0 if N==0), top-10
identifiers ranked by frequency descending with
identifier ascending tie-break including frequency,
bottom-10 identifiers ranked by frequency ascending with
identifier ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-richness`` anchors in
repo Markdown docs (exact set; no anchors invented).
Floats and top shares are rounded to 12 decimals; integer
counts stay exact. Stdlib only; target script is parsed
as text, never imported/executed.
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
EXPECTED_INDICES = [209.986486486486,
 208.763157894737,
 227.963121783876,
 233.984535369077,
 0.963121783877,
 213.367353495232,
 154,
 31,
 466,
 0.907725321888,
 0.268359643102,
 43,
 37,
 25,
 6.302702702703,
 3.0,
 10.247491096677,
 1.135062089116,
 1.128449502134,
 1.232233090724,
 1.264781272265,
 1.15333704592,
 0.232432432432,
 0.2,
 0.135062089116]
EXPECTED_BANDS = {'above_mean': ['EXPECTED_COLORS',
                'FileReport',
                'Optional',
                'Path',
                '__name__',
                'add',
                'append',
                'color',
                'counts',
                'cube',
                'cube_index',
                'cubes',
                'data',
                'dict',
                'duplicate_of',
                'entry',
                'error',
                'event',
                'events',
                'float',
                'fmt',
                'get',
                'group',
                'int',
                'is_int',
                'isinstance',
                'label',
                'len',
                'lines',
                'list',
                'match',
                'matches',
                'name',
                'path',
                'r',
                'report',
                'reports',
                'seed',
                'sorted',
                'str',
                'summary',
                'value',
                'verified'],
 'at_mean': [],
 'below_mean': ['ArgumentParser',
                'EVENT_FIELDS',
                'FINAL_FIELDS',
                'FINAL_KEY_RE',
                'IGNORECASE',
                'Iterable',
                'JSONDecodeError',
                'OSError',
                'REQUIRED_FIELDS',
                'SEED_RE',
                'Sequence',
                'SystemExit',
                'ValueError',
                '__file__',
                'absolute',
                'action',
                'add_argument',
                'aggregate',
                'all',
                'analyze_file',
                'any',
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
                'compile',
                'correct',
                'cwd',
                'dataclass',
                'default_factory',
                'deficient',
                'description',
                'digest',
                'directory',
                'discover_inputs',
                'dumps',
                'encoding',
                'enumerate',
                'errors',
                'event_colors',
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
                'found',
                'glob',
                'glob_module',
                'hashlib',
                'headers',
                'help',
                'hexdigest',
                'i',
                'in_box',
                'indent',
                'index',
                'inputs',
                'is_dir',
                'is_file',
                'is_number',
                'isfinite',
                'item',
                'items',
                'join',
                'json',
                'key',
                'key_color',
                'line',
                'lineno',
                'ljust',
                'loads',
                'lower',
                'main',
                'mark_duplicates',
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
                'resolve',
                'resolved',
                'row',
                'rows',
                'rstrip',
                'script_dir',
                'search',
                'seen',
                'seen_cubes',
                'seen_final',
                'self',
                'set',
                'setattr',
                'setdefault',
                'sha256',
                'sim_time',
                'status',
                'stderr',
                'strict_warnings',
                'sum',
                'sys',
                'total_counted',
                'type',
                'unique',
                'v',
                'valid',
                'values',
                'verified_percent',
                'w',
                'warn',
                'warnings',
                'widths']}
EXPECTED_BAND_COUNTS = {'above_mean': 43, 'at_mean': 0, 'below_mean': 142}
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
    band_keys = ["above_mean", "at_mean", "below_mean"]
    if n == 0 or total == 0:
        return {
            "indices": [0.0] * 6 + [0, 0, 0] + [0.0, 0.0]
            + [0, 0, 0] + [0.0] * 12,
            "bands": {k: [] for k in band_keys},
        }
    vals = list(freq.values())
    mu = total / n
    med = median_of(vals)
    var = sum((f - mu) ** 2 for f in vals) / n
    std = math.sqrt(var)
    fof = Counter(vals)
    f1, f2, f3 = fof.get(1, 0), fof.get(2, 0), fof.get(3, 0)
    chao_bc = n + f1 * (f1 - 1) / (2 * (f2 + 1))
    chao = n + f1 ** 2 / (2 * f2) if f2 else chao_bc
    jack1 = n + f1 * (total - 1) / total if total else 0.0
    jack2 = (n + f1 * (2 * total - 3) / total
             - f2 * (total - 2) ** 2 / (total * (total - 1))
             if total > 1 else 0.0)
    cov = 1 - f1 / total if total else 0.0
    rare = [f for f in vals if f <= 10]
    s_rare = len(rare)
    s_abund = n - s_rare
    n_rare = sum(rare)
    c_ace = 1 - f1 / n_rare if n_rare else 0.0
    if n_rare > 1 and c_ace:
        gamma2 = max(
            s_rare / c_ace
            * sum(k * (k - 1) * fof.get(k, 0)
                  for k in range(1, 11))
            / (n_rare * (n_rare - 1)) - 1, 0)
    else:
        gamma2 = 0.0
    ace = (s_abund + s_rare / c_ace + f1 / c_ace * gamma2
           if c_ace else 0.0)
    indices = [
        chao, chao_bc, jack1, jack2, cov, ace,
        s_rare, s_abund, n_rare, c_ace, gamma2,
        f1, f2, f3, mu, med, std,
        chao / n, chao_bc / n, jack1 / n, jack2 / n,
        ace / n, f1 / n, f2 / n, (chao - n) / n,
    ]
    # Exact mean comparisons: f_i vs mu == total/n, compared
    # as f_i*n vs total with integers, before any rounding.
    bands = {
        "above_mean": sorted(
            x for x, f in freq.items() if f * n > total),
        "at_mean": sorted(
            x for x, f in freq.items() if f * n == total),
        "below_mean": sorted(
            x for x, f in freq.items() if f * n < total),
    }
    return {"indices": indices, "bands": bands}


def rounded_profile(ids):
    p = profile(ids)
    return {
        "indices": [round(v, 12) if isinstance(v, float)
                        else v for v in p["indices"]],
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
        out += re.findall(r"analyze_results identifier-richness",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-richness", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_richness_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_analyze_results_identifier_richness_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_analyze_results_identifier_richness_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_analyze_results_identifier_richness_indices_exact():
    p = rounded_profile(identifier_stream())
    assert p["indices"] == EXPECTED_INDICES
    assert len(EXPECTED_INDICES) == 25


def test_analyze_results_identifier_richness_core_identities():
    (chao, chao_bc, jack1, jack2, cov, ace, s_rare,
     s_abund, n_rare, c_ace, gamma2, f1, f2, f3, mu, med,
     std) = EXPECTED_INDICES[:17]
    assert s_rare + s_abund == EXPECTED_DISTINCT
    assert c_ace == round(1 - f1 / n_rare, 12) or abs(
        c_ace - (1 - f1 / n_rare)) < 1e-9
    assert cov == round(1 - f1 / EXPECTED_TOTAL, 12) or abs(
        cov - (1 - f1 / EXPECTED_TOTAL)) < 1e-9
    assert mu == round(EXPECTED_TOTAL / EXPECTED_DISTINCT, 12)
    assert chao >= EXPECTED_DISTINCT
    assert chao_bc >= EXPECTED_DISTINCT
    assert jack1 >= EXPECTED_DISTINCT
    assert 0.0 <= cov <= 1.0
    assert 0.0 <= c_ace <= 1.0
    assert gamma2 >= 0.0 and std >= 0.0 and med > 0.0
    assert EXPECTED_FREQUENCY_OF_FREQUENCIES.get(1, 0) == f1
    assert EXPECTED_FREQUENCY_OF_FREQUENCIES.get(2, 0) == f2
    assert EXPECTED_FREQUENCY_OF_FREQUENCIES.get(3, 0) == f3


def test_analyze_results_identifier_richness_derived_exact():
    p = rounded_profile(identifier_stream())
    assert p["indices"][17:] == EXPECTED_INDICES[17:]
    chao, chao_bc = EXPECTED_INDICES[0], EXPECTED_INDICES[1]
    jack1, jack2 = EXPECTED_INDICES[2], EXPECTED_INDICES[3]
    ace = EXPECTED_INDICES[5]
    f1, f2 = EXPECTED_INDICES[11], EXPECTED_INDICES[12]
    for ratio, value in zip(
            EXPECTED_INDICES[17:],
            [chao, chao_bc, jack1, jack2, ace, f1, f2,
             chao - EXPECTED_DISTINCT]):
        expected = value / EXPECTED_DISTINCT
        assert ratio == round(expected, 12) or abs(
            ratio - expected) < 1e-6


def test_analyze_results_identifier_richness_bands_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in EXPECTED_BANDS.items()} \
        == EXPECTED_BAND_COUNTS


def test_analyze_results_identifier_richness_band_partition():
    keys = ["above_mean", "at_mean", "below_mean"]
    assert list(EXPECTED_BANDS) == keys
    flat = [x for k in keys for x in EXPECTED_BANDS[k]]
    assert len(flat) == EXPECTED_DISTINCT
    assert len(set(flat)) == EXPECTED_DISTINCT
    for k in EXPECTED_BANDS:
        assert EXPECTED_BANDS[k] == sorted(EXPECTED_BANDS[k])
    assert set(flat) == set(frequencies(identifier_stream()))


def test_analyze_results_identifier_richness_band_frequencies():
    freq = frequencies(identifier_stream())
    for x in EXPECTED_BANDS["above_mean"]:
        assert freq[x] * EXPECTED_DISTINCT > EXPECTED_TOTAL
    for x in EXPECTED_BANDS["at_mean"]:
        assert freq[x] * EXPECTED_DISTINCT == EXPECTED_TOTAL
    for x in EXPECTED_BANDS["below_mean"]:
        assert freq[x] * EXPECTED_DISTINCT < EXPECTED_TOTAL


def test_analyze_results_identifier_richness_ordering_exact():
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_INDICES[15]
    assert EXPECTED_INDICES[15] <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_INDICES[14]
    assert EXPECTED_INDICES[14] <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_INDICES[0] >= EXPECTED_DISTINCT
    assert EXPECTED_INDICES[1] >= EXPECTED_DISTINCT
    assert 0.0 <= EXPECTED_INDICES[4] <= 1.0
    assert EXPECTED_INDICES[5] >= 0.0


def test_analyze_results_identifier_richness_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_analyze_results_identifier_richness_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_analyze_results_identifier_richness_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] \
        == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_analyze_results_identifier_richness_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_analyze_results_identifier_richness_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    p = rounded_profile(ids)
    assert p["indices"] == [
        6.0, 4.5, 5.714285714286, 6.547619047619,
        0.714285714286, 5.786666666667, 4, 0, 7,
        0.714285714286, 0.066666666667, 2, 1, 1, 1.75, 1.5,
        0.829156197589, 1.5, 1.125, 1.428571428571,
        1.636904761905, 1.446666666667, 0.5, 0.25, 0.5]
    assert p["bands"] == {"above_mean": ["a", "c"],
                          "at_mean": [],
                          "below_mean": ["C", "b"]}
    # Frequencies 1,2,3,4,10 (N=20, n=5, mu=4, median=3):
    # d at f_i == mu exactly, so d is in the at_mean band.
    big = ["a"] + ["b"] * 2 + ["c"] * 3 + ["d"] * 4 + ["e"] * 10
    p = rounded_profile(big)
    assert p["indices"] == [
        5.5, 5.0, 5.95, 5.997368421053, 0.95, 5.814258638285,
        5, 0, 20, 0.95, 0.523545706371, 1, 1, 1, 4.0, 3.0,
        3.162277660168, 1.1, 1.0, 1.19, 1.199473684211,
        1.162851727657, 0.2, 0.2, 0.1]
    assert p["bands"] == {"above_mean": ["e"],
                          "at_mean": ["d"],
                          "below_mean": ["a", "b", "c"]}
    # Empty edge.
    p = rounded_profile([])
    assert p["indices"] == ([0.0] * 6 + [0, 0, 0]
                            + [0.0, 0.0] + [0, 0, 0]
                            + [0.0] * 12)
    assert all(v == [] for v in p["bands"].values())
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Single distinct identifier, N=2.
    p = rounded_profile(["a", "a"])
    assert p["indices"] == [
        1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1, 0, 2, 1.0, 0.0,
        0, 1, 0, 2.0, 2.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        0.0, 1.0, 0.0]
    assert p["bands"] == {"above_mean": [],
                          "at_mean": ["a"],
                          "below_mean": []}
    # Single identifier, N=1: jackknife2/ACE are 0.0.
    p = rounded_profile(["a"])
    assert p["indices"] == [
        1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1, 0, 1, 0.0, 0.0,
        1, 0, 0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 0.0, 0.0,
        1.0, 0.0, 0.0]


def test_analyze_results_identifier_richness_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
