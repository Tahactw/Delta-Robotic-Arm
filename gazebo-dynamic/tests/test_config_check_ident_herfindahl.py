"""Static parity contract (#4545): scripts/config_check.py
identifier-herfindahl concentration/herfindahl vs documented
identifier-herfindahl anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
identifiers are distinct case-sensitively, exactly as written; let
n = distinct count, N = total identifiers, f_i = frequency of distinct
identifier i, p_i = f_i / N; Herfindahl-Hirschman index
HHI = sum(p_i^2), effective number = 1 / HHI, Simpson diversity
= 1 - HHI, normalized HHI = (HHI - 1/n) / (1 - 1/n), with the ticket
edge cases): total/distinct identifiers, maximum/minimum frequency
with sorted identifier lists at each, mean and median frequency, HHI,
effective number, Simpson diversity, normalized HHI, top-1/top-5/top-10
frequency shares, top-10 identifiers ranked by frequency descending
with identifier ascending tie-break including frequency and p_i, full
frequency-of-frequencies distribution, first/last identifiers, a
SHA-256 digest of the ordered identifier stream, and documented
``identifier-herfindahl`` anchors in repo Markdown docs (exact empty
set; no occurrence). Mean, HHI, effective number, Simpson diversity,
normalized HHI, shares and p_i are rounded to 12 decimals. Stdlib
only; target script is parsed as text, never imported/executed.
"""
import ast
import hashlib
import re
import statistics
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "config_check.py"

EXPECTED_TOTAL = 542
EXPECTED_DISTINCT = 132
EXPECTED_MAX_FREQUENCY = 27
EXPECTED_MAX_SORTED = ['report']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['ArgumentParser', 'Exception', 'I', 'Match', 'OSError', 'ValueError', '__doc__', '__file__', '__name__', 'abs', 'argparse', 'bool', 'dataclass', 'default_factory', 'description', 'encoding', 'ensure_ascii', 'exit', 'field', 'fromstring', 'indent', 'isfinite', 'len', 'math', 'parse_args', 'resolve', 'search', 'splitlines', 'strict', 'strip', 'sys']
EXPECTED_MEAN = 4.106060606061
EXPECTED_MEDIAN = 3.0
EXPECTED_HHI = 0.015754142781
EXPECTED_EFFECTIVE = 63.4753673293
EXPECTED_SIMPSON = 0.984245857219
EXPECTED_NORMALIZED = 0.008240815627
EXPECTED_TOP1_SHARE = 0.049815498155
EXPECTED_TOP5_SHARE = 0.19557195572
EXPECTED_TOP10_SHARE = 0.291512915129
EXPECTED_TOP10 = [(1, 'report', 27, 0.049815498155), (2, 'float', 22, 0.040590405904), (3, 'str', 21, 0.038745387454), (4, 'text', 19, 0.035055350554), (5, 'add', 17, 0.031365313653), (6, 'int', 14, 0.025830258303), (7, 'group', 11, 0.020295202952), (8, 'ParseError', 9, 0.016605166052), (9, 'Path', 9, 0.016605166052), (10, 'args', 9, 0.016605166052)]
EXPECTED_FREQUENCY_OF_FREQUENCIES = {1: 31, 2: 32, 3: 19, 4: 8, 5: 13, 6: 7, 7: 6, 8: 3, 9: 6, 11: 1, 14: 1, 17: 1, 19: 1, 21: 1, 22: 1, 27: 1}
EXPECTED_FIRST = 'TOL'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = "f3e6e5693bd375385646821d627c09c274ce9a964c8f6ce5cf84ef8cfd89a5ff"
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
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef,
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


def herfindahl_profile(ids):
    freq = frequencies(ids)
    n = len(freq)
    total = len(ids)
    if total == 0:
        return 0.0, 0.0, 0.0, 0.0
    hhi = sum((f / total) ** 2 for f in freq.values())
    effective = 1 / hhi if hhi else 0.0
    simpson = 1 - hhi
    if n <= 1:
        normalized = 1.0
    else:
        normalized = (hhi - 1 / n) / (1 - 1 / n)
    return hhi, effective, simpson, normalized


def rounded_profile(ids):
    return tuple(round(x, 12) for x in herfindahl_profile(ids))


def top_share(ids, k):
    if not ids:
        return 0.0
    freqs = sorted(frequencies(ids).values(), reverse=True)
    return round(sum(freqs[:k]) / len(ids), 12)


def top10(ids):
    total = len(ids)
    return [(r + 1, ident, f, round(f / total, 12) if total else 0.0)
            for r, (ident, f) in enumerate(ranked(ids)[:10])]


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"config_check identifier-herfindahl", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-herfindahl", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_herfindahl_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_config_check_identifier_herfindahl_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_config_check_identifier_herfindahl_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_config_check_identifier_herfindahl_mean_exact():
    ids = identifier_stream()
    assert round(len(ids) / len(set(ids)), 12) == EXPECTED_MEAN
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MEAN
    assert EXPECTED_MEAN <= EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_herfindahl_median_exact():
    freq = frequencies(identifier_stream())
    assert statistics.median(freq.values()) == EXPECTED_MEDIAN
    assert EXPECTED_MIN_FREQUENCY <= EXPECTED_MEDIAN
    assert EXPECTED_MEDIAN <= EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_herfindahl_hhi_effective_exact():
    hhi, effective, _, _ = rounded_profile(identifier_stream())
    assert hhi == EXPECTED_HHI
    assert effective == EXPECTED_EFFECTIVE
    assert 0.0 < EXPECTED_HHI <= 1.0
    assert EXPECTED_EFFECTIVE >= 1.0


def test_config_check_identifier_herfindahl_simpson_normalized_exact():
    _, _, simpson, normalized = rounded_profile(identifier_stream())
    assert simpson == EXPECTED_SIMPSON
    assert normalized == EXPECTED_NORMALIZED
    assert round(1 - EXPECTED_HHI, 12) == EXPECTED_SIMPSON
    assert 0.0 <= EXPECTED_NORMALIZED <= 1.0


def test_config_check_identifier_herfindahl_top_shares_exact():
    ids = identifier_stream()
    assert top_share(ids, 1) == EXPECTED_TOP1_SHARE
    assert top_share(ids, 5) == EXPECTED_TOP5_SHARE
    assert top_share(ids, 10) == EXPECTED_TOP10_SHARE
    assert EXPECTED_TOP1_SHARE <= EXPECTED_TOP5_SHARE
    assert EXPECTED_TOP5_SHARE <= EXPECTED_TOP10_SHARE <= 1.0


def test_config_check_identifier_herfindahl_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert [r for r, _, _, _ in EXPECTED_TOP10] == list(range(1, 11))
    assert EXPECTED_TOP10[0][2] == EXPECTED_MAX_FREQUENCY


def test_config_check_identifier_herfindahl_distribution_exact():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_config_check_identifier_herfindahl_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    assert ranked(ids) == [("c", 3), ("a", 2), ("C", 1), ("b", 1)]
    hhi, effective, simpson, normalized = herfindahl_profile(ids)
    expected_hhi = (3 / 7) ** 2 + (2 / 7) ** 2 + 2 * (1 / 7) ** 2
    assert hhi == expected_hhi
    assert effective == 1 / expected_hhi
    assert simpson == 1 - expected_hhi
    assert normalized == (expected_hhi - 1 / 4) / (1 - 1 / 4)
    assert herfindahl_profile([]) == (0.0, 0.0, 0.0, 0.0)
    assert herfindahl_profile(["x", "x"]) == (1.0, 1.0, 0.0, 1.0)
    assert top_share(ids, 1) == round(3 / 7, 12)
    assert top_share([], 5) == 0.0


def test_config_check_identifier_herfindahl_first_last_digest_doc_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
