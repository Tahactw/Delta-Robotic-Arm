"""Static parity contract (#5053): scripts/analyze_results.py
identifier-evenness profile vs documented
identifier-evenness anchors.

Pins exact ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every
occurrence; identifiers are distinct case-sensitively, exactly
as written; let n = distinct count, N = total identifiers,
f_i = frequency of distinct identifier i, p_i = f_i/N,
mean mu = N/n (0.0 if n==0), median is type-7 Q(0.5),
population std as usual; evenness indices are Shannon
H = -sum(p_i*ln(p_i)), Hmax = ln(n), Pielou J = H/Hmax,
Heip E = (exp(H)-1)/(n-1), Buzas-Gibson E = exp(H)/n,
Alatalo E = ((1/sum(p_i^2))-1)/(exp(H)-1), Brillouin
HB = (lgamma(N+1) - sum(lgamma(f_i+1)))/N, Brillouin
evenness E_HB = HB/HBmax where
HBmax = (lgamma(N+1) - r*lgamma(q+1) - (n-r)*lgamma(q))/N
with q = N//n and r = N-q*n, Simpson lambda = sum(p_i^2),
inverse Simpson D2 = 1/lambda and Simpson evenness
E_D = D2/n; each index is 0.0 if its denominator is 0 or
undefined (n<=1 for J/Heip, exp(H)==1 for Alatalo, N==0
for HB, and all indices 0.0 for the empty stream);
counts and sorted identifier lists with f_i > mu,
f_i == mu and f_i < mu use exact comparisons before
rounding, empty lists if n==0): total/distinct
identifiers, maximum/minimum frequency with sorted
identifier lists at each, the 20 pinned values in the
order [H, Hmax, J, Heip, Buzas-Gibson, Alatalo, HB,
HBmax, E_HB, lambda, D2, E_D, exp(H), mu, median,
population std, J-BuzasGibson, J-Heip, E_HB-J, E_D-J],
mean-band counts and sorted lists,
top-1/top-5/top-10 frequency shares (sum of largest k
frequencies / N, k capped at n; 0.0 if N==0), top-10
identifiers ranked by frequency descending with
identifier ascending tie-break including frequency,
bottom-10 identifiers ranked by frequency ascending with
identifier ascending tie-break including frequency, full
frequency-of-frequencies distribution, first/last
identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-evenness`` anchors in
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
EXPECTED_INDICES = [4.549927325437,
 5.220355825078,
 0.871574175764,
 0.508834408673,
 0.511489357815,
 0.531641008172,
 4.304690428209,
 5.219503470251,
 0.824731787754,
 0.019694665023,
 50.775171795638,
 0.274460388085,
 94.625531195862,
 6.302702702703,
 3.0,
 10.247491096677,
 0.360084817948,
 0.362739767091,
 -0.04684238801,
 -0.597113787679]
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
            "indices": [0.0] * 20,
            "bands": {k: [] for k in band_keys},
        }
    vals = list(freq.values())
    mu = total / n
    med = median_of(vals)
    var = sum((f - mu) ** 2 for f in vals) / n
    std = math.sqrt(var)
    probs = [f / total for f in vals]
    entropy = -sum(p * math.log(p) for p in probs)
    entropy_max = math.log(n) if n > 0 else 0.0
    pielou = (entropy / entropy_max
              if n > 1 and entropy_max else 0.0)
    exp_entropy = math.exp(entropy)
    heip = (exp_entropy - 1) / (n - 1) if n > 1 else 0.0
    buzas_gibson = exp_entropy / n if n else 0.0
    simpson = sum(p * p for p in probs)
    alatalo = (((1 / simpson) - 1) / (exp_entropy - 1)
               if simpson and exp_entropy != 1 else 0.0)
    brillouin = ((math.lgamma(total + 1)
                  - sum(math.lgamma(f + 1) for f in vals))
                 / total if total else 0.0)
    quotient = total // n
    remainder = total - quotient * n
    brillouin_max = ((math.lgamma(total + 1)
                      - remainder * math.lgamma(quotient + 1)
                      - (n - remainder)
                      * math.lgamma(quotient)) / total
                     if total and quotient >= 1 else 0.0)
    brillouin_evenness = (brillouin / brillouin_max
                          if brillouin_max else 0.0)
    inverse_simpson = 1 / simpson if simpson else 0.0
    simpson_evenness = inverse_simpson / n if n else 0.0
    indices = [
        entropy, entropy_max, pielou, heip, buzas_gibson,
        alatalo, brillouin, brillouin_max,
        brillouin_evenness, simpson, inverse_simpson,
        simpson_evenness, exp_entropy, mu, med, std,
        pielou - buzas_gibson, pielou - heip,
        brillouin_evenness - pielou,
        simpson_evenness - pielou,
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
        "indices": [(round(v, 12) or 0.0)
                        if isinstance(v, float) else v
                        for v in p["indices"]],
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
        out += re.findall(r"analyze_results identifier-evenness",
                          text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-evenness", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_evenness_total_distinct():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_analyze_results_identifier_evenness_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_analyze_results_identifier_evenness_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(),
                        EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_analyze_results_identifier_evenness_indices_exact():
    p = rounded_profile(identifier_stream())
    assert p["indices"] == EXPECTED_INDICES
    assert len(EXPECTED_INDICES) == 20


def test_analyze_results_identifier_evenness_core_identities():
    (entropy, entropy_max, pielou, heip, buzas_gibson,
     alatalo, brillouin, brillouin_max, brillouin_evenness,
     simpson, inverse_simpson, simpson_evenness,
     exp_entropy, mu, med, std) = EXPECTED_INDICES[:16]
    assert entropy_max == round(
        math.log(EXPECTED_DISTINCT), 12)
    assert pielou == round(entropy / entropy_max, 12) or abs(
        pielou - entropy / entropy_max) < 1e-9
    assert exp_entropy == round(math.exp(entropy), 12) or abs(
        exp_entropy - math.exp(entropy)) < 1e-6
    assert buzas_gibson == round(
        exp_entropy / EXPECTED_DISTINCT, 12) or abs(
        buzas_gibson - exp_entropy / EXPECTED_DISTINCT) < 1e-9
    assert heip == round(
        (exp_entropy - 1) / (EXPECTED_DISTINCT - 1), 12) or abs(
        heip - (exp_entropy - 1)
        / (EXPECTED_DISTINCT - 1)) < 1e-9
    assert brillouin_evenness == round(
        brillouin / brillouin_max, 12) or abs(
        brillouin_evenness - brillouin / brillouin_max) < 1e-9
    assert inverse_simpson == round(1 / simpson, 12) or abs(
        inverse_simpson - 1 / simpson) < 1e-6
    assert simpson_evenness == round(
        inverse_simpson / EXPECTED_DISTINCT, 12) or abs(
        simpson_evenness
        - inverse_simpson / EXPECTED_DISTINCT) < 1e-9
    assert mu == round(EXPECTED_TOTAL / EXPECTED_DISTINCT, 12)
    assert 0.0 <= pielou <= 1.0
    assert 0.0 <= heip <= 1.0
    assert 0.0 <= buzas_gibson <= 1.0
    assert 0.0 < simpson <= 1.0
    assert alatalo >= 0.0 and std >= 0.0 and med > 0.0


def test_analyze_results_identifier_evenness_derived_exact():
    p = rounded_profile(identifier_stream())
    assert p["indices"][16:] == EXPECTED_INDICES[16:]
    pielou, heip, buzas_gibson = (
        EXPECTED_INDICES[2], EXPECTED_INDICES[3],
        EXPECTED_INDICES[4])
    brillouin_evenness = EXPECTED_INDICES[8]
    simpson_evenness = EXPECTED_INDICES[11]
    for diff, value in zip(
            EXPECTED_INDICES[16:],
            [pielou - buzas_gibson, pielou - heip,
             brillouin_evenness - pielou,
             simpson_evenness - pielou]):
        assert diff == round(value, 12) or abs(
            diff - value) < 1e-9


def test_analyze_results_identifier_evenness_bands_exact():
    p = rounded_profile(identifier_stream())
    assert p["bands"] == EXPECTED_BANDS
    assert {k: len(v) for k, v in EXPECTED_BANDS.items()} \
        == EXPECTED_BAND_COUNTS


def test_analyze_results_identifier_evenness_band_partition():
    keys = ["above_mean", "at_mean", "below_mean"]
    assert list(EXPECTED_BANDS) == keys
    flat = [x for k in keys for x in EXPECTED_BANDS[k]]
    assert len(flat) == EXPECTED_DISTINCT
    assert len(set(flat)) == EXPECTED_DISTINCT
    for k in EXPECTED_BANDS:
        assert EXPECTED_BANDS[k] == sorted(EXPECTED_BANDS[k])
    assert set(flat) == set(frequencies(identifier_stream()))


def test_analyze_results_identifier_evenness_band_frequencies():
    freq = frequencies(identifier_stream())
    for x in EXPECTED_BANDS["above_mean"]:
        assert freq[x] * EXPECTED_DISTINCT > EXPECTED_TOTAL
    for x in EXPECTED_BANDS["at_mean"]:
        assert freq[x] * EXPECTED_DISTINCT == EXPECTED_TOTAL
    for x in EXPECTED_BANDS["below_mean"]:
        assert freq[x] * EXPECTED_DISTINCT < EXPECTED_TOTAL


def test_analyze_results_identifier_evenness_ordering_exact():
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_INDICES[14]
    assert EXPECTED_INDICES[14] <= EXPECTED_MAX_FREQUENCY
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_INDICES[13]
    assert EXPECTED_INDICES[13] <= EXPECTED_MAX_FREQUENCY
    assert 0.0 <= EXPECTED_INDICES[0] <= EXPECTED_INDICES[1]
    assert 0.0 <= EXPECTED_INDICES[2] <= 1.0
    assert 0.0 <= EXPECTED_INDICES[3] <= 1.0
    assert 0.0 <= EXPECTED_INDICES[4] <= 1.0
    assert 0.0 < EXPECTED_INDICES[9] <= 1.0
    assert EXPECTED_INDICES[10] >= 1.0
    assert 0.0 <= EXPECTED_INDICES[11] <= 1.0


def test_analyze_results_identifier_evenness_top_shares_exact():
    shares = [round(x, 12)
              for x in top_shares(identifier_stream())]
    assert shares == EXPECTED_TOP_SHARES
    assert len(shares) == 3
    assert shares == sorted(shares)
    assert all(0.0 <= s <= 1.0 for s in shares)


def test_analyze_results_identifier_evenness_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_analyze_results_identifier_evenness_bottom10_exact():
    assert bottom10(identifier_stream()) == EXPECTED_BOTTOM10
    assert len(EXPECTED_BOTTOM10) == 10
    assert [r for r, _, _ in EXPECTED_BOTTOM10] \
        == list(range(1, 11))
    assert EXPECTED_BOTTOM10[0][2] == EXPECTED_MIN_FREQUENCY


def test_analyze_results_identifier_evenness_distribution():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_analyze_results_identifier_evenness_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    p = rounded_profile(ids)
    assert p["indices"] == [
        1.277034259466, 1.38629436112, 0.921185496589,
        0.861996275686, 0.896497206764, 0.876518352651,
        0.862893530182, 1.217880194438, 0.708520866111,
        0.30612244898, 3.266666666667, 0.816666666667,
        3.585988827057, 1.75, 1.5, 0.829156197589,
        0.024688289824, 0.059189220903, -0.212664630478,
        -0.104518829922]
    assert p["bands"] == {"above_mean": ["a", "c"],
                          "at_mean": [],
                          "below_mean": ["C", "b"]}
    # Frequencies 1,2,3,4,10 (N=20, n=5, mu=4, median=3):
    # d at f_i == mu exactly, so d is in the at_mean band.
    big = ["a"] + ["b"] * 2 + ["c"] * 3 + ["d"] * 4 + ["e"] * 10
    p = rounded_profile(big)
    assert p["indices"] == [
        1.333074293477, 1.609437912434, 0.8282856289,
        0.698171327691, 0.758537062153, 0.743701078284,
        1.078412170377, 1.668840955731, 0.646204281285,
        0.325, 3.076923076923, 0.615384615385,
        3.792685310766, 4.0, 3.0, 3.162277660168,
        0.069748566747, 0.130114301209, -0.182081347615,
        -0.212901013516]
    assert p["bands"] == {"above_mean": ["e"],
                          "at_mean": ["d"],
                          "below_mean": ["a", "b", "c"]}
    # Empty edge.
    p = rounded_profile([])
    assert p["indices"] == [0.0] * 20
    assert all(v == [] for v in p["bands"].values())
    assert top_shares([]) == [0.0, 0.0, 0.0]
    # Single distinct identifier, N=2.
    p = rounded_profile(["a", "a"])
    assert p["indices"] == [
        0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.34657359028,
        0.0, 1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 0.0, -1.0, 0.0,
        0.0, 1.0]
    assert p["bands"] == {"above_mean": [],
                          "at_mean": ["a"],
                          "below_mean": []}
    # Single identifier, N=1.
    p = rounded_profile(["a"])
    assert p["indices"] == [
        0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0,
        1.0, 1.0, 1.0, 1.0, 1.0, 0.0, -1.0, 0.0, 0.0, 1.0]


def test_analyze_results_identifier_evenness_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
