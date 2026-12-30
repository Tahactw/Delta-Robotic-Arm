"""Static parity contract (#4423): scripts/analyze_results.py identifier-hapax
distribution/hapax vs documented identifier-hapax anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
identifiers are distinct case-sensitively, exactly as written, and
frequency is the occurrence count of each distinct identifier; a hapax
identifier has frequency exactly 1, a dis identifier frequency
exactly 2, and repeated identifiers have frequency at least 2):
total/distinct identifiers, hapax distinct and occurrence counts,
sorted hapax identifier list, dis distinct count, sorted dis
identifier list, repeated distinct and occurrence counts, non-hapax
occurrence count, maximum frequency, sorted list of identifiers at
maximum frequency, full frequency-of-frequencies distribution
(frequency -> number of distinct identifiers with that frequency),
first/last identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-hapax`` anchors in repo Markdown
docs (exact empty set; no occurrence).
Stdlib only; target script is parsed as text, never imported/executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "analyze_results.py"

EXPECTED_TOTAL = 1166
EXPECTED_DISTINCT = 185
EXPECTED_HAPAX_DISTINCT = 43
EXPECTED_HAPAX_OCCURRENCES = 43
EXPECTED_HAPAX_SORTED = ['Iterable', 'JSONDecodeError', 'SystemExit', 'ValueError', '__file__', 'absolute', 'all', 'asdict', 'colno', 'dataclass', 'description', 'dumps', 'encoding', 'expanduser', 'extend', 'file', 'glob_module', 'hashlib', 'hexdigest', 'indent', 'isfinite', 'lineno', 'ljust', 'loads', 'lower', 'math', 'max', 'msg', 'nargs', 'parse_args', 'property', 'range', 'read_bytes', 'read_text', 'rstrip', 'search', 'setattr', 'setdefault', 'sha256', 'stderr', 'strict_warnings', 'sys', 'values']
EXPECTED_DIS_DISTINCT = 37
EXPECTED_DIS_SORTED = ['ArgumentParser', 'EVENT_FIELDS', 'FINAL_FIELDS', 'FINAL_KEY_RE', 'IGNORECASE', 'SEED_RE', 'action', 'analyze_file', 'any', 'argparse', 'belt', 'build_parser', 'c', 'candidates', 'cell', 'cells', 'compile', 'cwd', 'discover_inputs', 'enumerate', 'final_in_correct_box', 'index', 'is_dir', 'main', 'mark_duplicates', 'names', 'p', 'parent', 'parse_filename_seed', 'payload', 'render_text', 'resolve', 'script_dir', 'self', 'sim_time', 'v', 'w']
EXPECTED_REPEATED_DISTINCT = 142
EXPECTED_REPEATED_OCCURRENCES = 1123
EXPECTED_NON_HAPAX_OCCURRENCES = 1123
EXPECTED_MAX_FREQUENCY = 104
EXPECTED_MAX_SORTED = ['report']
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


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"analyze_results identifier-hapax", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-hapax", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_hapax_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_analyze_results_identifier_hapax_counts_exact():
    ids = identifier_stream()
    assert len(at_frequency(ids, 1)) == EXPECTED_HAPAX_DISTINCT
    assert EXPECTED_HAPAX_OCCURRENCES == EXPECTED_HAPAX_DISTINCT
    assert EXPECTED_HAPAX_OCCURRENCES \
        + EXPECTED_NON_HAPAX_OCCURRENCES == EXPECTED_TOTAL
    assert EXPECTED_REPEATED_OCCURRENCES \
        == EXPECTED_NON_HAPAX_OCCURRENCES


def test_analyze_results_identifier_hapax_sorted_list_exact():
    assert at_frequency(identifier_stream(), 1) \
        == EXPECTED_HAPAX_SORTED
    assert len(EXPECTED_HAPAX_SORTED) == EXPECTED_HAPAX_DISTINCT
    assert EXPECTED_HAPAX_SORTED == sorted(EXPECTED_HAPAX_SORTED)


def test_analyze_results_identifier_hapax_dis_exact():
    ids = identifier_stream()
    assert at_frequency(ids, 2) == EXPECTED_DIS_SORTED
    assert len(EXPECTED_DIS_SORTED) == EXPECTED_DIS_DISTINCT
    assert not set(EXPECTED_DIS_SORTED) & set(EXPECTED_HAPAX_SORTED)


def test_analyze_results_identifier_hapax_repeated_exact():
    freq = frequencies(identifier_stream())
    repeated = [x for x, f in freq.items() if f >= 2]
    assert len(repeated) == EXPECTED_REPEATED_DISTINCT
    assert sum(freq[x] for x in repeated) \
        == EXPECTED_REPEATED_OCCURRENCES
    assert EXPECTED_HAPAX_DISTINCT + EXPECTED_REPEATED_DISTINCT \
        == EXPECTED_DISTINCT


def test_analyze_results_identifier_hapax_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_analyze_results_identifier_hapax_distribution_exact():
    freq = frequencies(identifier_stream())
    assert dict(sorted(Counter(freq.values()).items())) \
        == EXPECTED_FREQUENCY_OF_FREQUENCIES
    assert sum(EXPECTED_FREQUENCY_OF_FREQUENCIES.values()) \
        == EXPECTED_DISTINCT
    assert sum(f * n for f, n in
               EXPECTED_FREQUENCY_OF_FREQUENCIES.items()) \
        == EXPECTED_TOTAL
    assert EXPECTED_FREQUENCY_OF_FREQUENCIES[1] \
        == EXPECTED_HAPAX_DISTINCT
    assert EXPECTED_FREQUENCY_OF_FREQUENCIES[2] \
        == EXPECTED_DIS_DISTINCT


def test_analyze_results_identifier_hapax_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    assert at_frequency(ids, 1) == ["C", "b"]
    assert at_frequency(ids, 2) == ["a"]
    assert at_frequency(ids, 3) == ["c"]
    assert dict(sorted(Counter(
        frequencies(ids).values()).items())) == {1: 2, 2: 1, 3: 1}


def test_analyze_results_identifier_hapax_first_last_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_analyze_results_doc_identifier_hapax_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
