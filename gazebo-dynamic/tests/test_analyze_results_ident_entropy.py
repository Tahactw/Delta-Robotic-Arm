"""Static parity contract (#4453): scripts/analyze_results.py identifier-entropy
distribution/entropy vs documented identifier-entropy anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
identifiers are distinct case-sensitively, exactly as written; for each
distinct identifier with frequency f and total N, p = f/N, Shannon
entropy H = -sum(p * log2(p)) bits, effective vocabulary = 2**H, and
normalized entropy = H / log2(distinct) when distinct > 1 else 0.0):
total/distinct identifiers, maximum/minimum frequency with sorted
identifier lists at each, entropy/effective vocabulary/normalized
entropy rounded to 12 decimal places, top-10 identifiers by frequency
(frequency descending, identifier ascending tie-break), full
frequency-of-frequencies distribution, first/last identifiers, a
SHA-256 digest of the ordered identifier stream, and documented
``identifier-entropy`` anchors in repo Markdown docs (exact empty
set; no occurrence).
Stdlib only; target script is parsed as text, never imported/executed.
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
EXPECTED_ENTROPY = 6.564157588813
EXPECTED_EFFECTIVE_VOCABULARY = 94.625531195862
EXPECTED_NORMALIZED_ENTROPY = 0.871574175764
EXPECTED_TOP10 = [('report', 104), ('error', 44), ('name', 36), ('r', 32), ('cubes', 30), ('path', 30), ('value', 30), ('data', 26), ('color', 23), ('get', 23)]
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


def entropy_profile(ids):
    freq = frequencies(ids)
    total = len(ids)
    distinct = len(freq)
    entropy = -sum((f / total) * math.log2(f / total)
                   for f in freq.values())
    normalized = entropy / math.log2(distinct) if distinct > 1 else 0.0
    return (round(entropy, 12), round(2 ** entropy, 12),
            round(normalized, 12))


def top10(ids):
    return sorted(frequencies(ids).items(),
                  key=lambda kv: (-kv[1], kv[0]))[:10]


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"analyze_results identifier-entropy", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-entropy", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_entropy_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_analyze_results_identifier_entropy_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_analyze_results_identifier_entropy_minimum_exact():
    freq = frequencies(identifier_stream())
    assert min(freq.values()) == EXPECTED_MIN_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED
    assert EXPECTED_MIN_SORTED == sorted(EXPECTED_MIN_SORTED)


def test_analyze_results_identifier_entropy_value_exact():
    entropy, _, _ = entropy_profile(identifier_stream())
    assert entropy == EXPECTED_ENTROPY


def test_analyze_results_identifier_entropy_effective_exact():
    _, effective, _ = entropy_profile(identifier_stream())
    assert effective == EXPECTED_EFFECTIVE_VOCABULARY
    assert 1.0 <= effective <= EXPECTED_DISTINCT


def test_analyze_results_identifier_entropy_normalized_exact():
    _, _, normalized = entropy_profile(identifier_stream())
    assert normalized == EXPECTED_NORMALIZED_ENTROPY
    assert 0.0 <= normalized <= 1.0


def test_analyze_results_identifier_entropy_top10_exact():
    assert top10(identifier_stream()) == EXPECTED_TOP10
    assert len(EXPECTED_TOP10) == 10
    assert EXPECTED_TOP10[0][1] == EXPECTED_MAX_FREQUENCY


def test_analyze_results_identifier_entropy_distribution_exact():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL


def test_analyze_results_identifier_entropy_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    assert top10(ids) == [("c", 3), ("a", 2), ("C", 1), ("b", 1)]
    entropy, effective, normalized = entropy_profile(ids)
    assert entropy == round(-sum((f / 7) * math.log2(f / 7)
                                 for f in (2, 1, 1, 3)), 12)
    raw = -sum((f / 7) * math.log2(f / 7) for f in (2, 1, 1, 3))
    assert effective == round(2 ** raw, 12)
    assert 0.0 < normalized < 1.0
    assert entropy_profile(["x"]) == (0.0, 1.0, 0.0)


def test_analyze_results_identifier_entropy_first_last_digest_doc_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
