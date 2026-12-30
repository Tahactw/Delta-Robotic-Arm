"""Static parity contract (#4425): scripts/config_check.py identifier-hapax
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
SCRIPT = ROOT / "scripts" / "config_check.py"

EXPECTED_TOTAL = 542
EXPECTED_DISTINCT = 132
EXPECTED_HAPAX_DISTINCT = 31
EXPECTED_HAPAX_OCCURRENCES = 31
EXPECTED_HAPAX_SORTED = ['ArgumentParser', 'Exception', 'I', 'Match', 'OSError', 'ValueError', '__doc__', '__file__', '__name__', 'abs', 'argparse', 'bool', 'dataclass', 'default_factory', 'description', 'encoding', 'ensure_ascii', 'exit', 'field', 'fromstring', 'indent', 'isfinite', 'len', 'math', 'parse_args', 'resolve', 'search', 'splitlines', 'strict', 'strip', 'sys']
EXPECTED_DIS_DISTINCT = 32
EXPECTED_DIS_SORTED = ['ET', 'a', 'action', 'append', 'argv', 'b', 'belt', 'belt_mm', 'detail', 'dumps', 'e', 'findtext', 'flags', 'iter', 'main', 'name', 'parent', 'parse_readme', 'parse_run_sh', 'parse_runbook', 'parse_world', 'pattern', 'property', 'run_checks', 's', 'seed', 'seed_values', 'set', 'status', 'sum', 'tuple', 'what']
EXPECTED_REPEATED_DISTINCT = 101
EXPECTED_REPEATED_OCCURRENCES = 511
EXPECTED_NON_HAPAX_OCCURRENCES = 511
EXPECTED_MAX_FREQUENCY = 27
EXPECTED_MAX_SORTED = ['report']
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


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"config_check identifier-hapax", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-hapax", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_hapax_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(frequencies(ids).values()) == EXPECTED_TOTAL


def test_config_check_identifier_hapax_counts_exact():
    ids = identifier_stream()
    assert len(at_frequency(ids, 1)) == EXPECTED_HAPAX_DISTINCT
    assert EXPECTED_HAPAX_OCCURRENCES == EXPECTED_HAPAX_DISTINCT
    assert EXPECTED_HAPAX_OCCURRENCES \
        + EXPECTED_NON_HAPAX_OCCURRENCES == EXPECTED_TOTAL
    assert EXPECTED_REPEATED_OCCURRENCES \
        == EXPECTED_NON_HAPAX_OCCURRENCES


def test_config_check_identifier_hapax_sorted_list_exact():
    assert at_frequency(identifier_stream(), 1) \
        == EXPECTED_HAPAX_SORTED
    assert len(EXPECTED_HAPAX_SORTED) == EXPECTED_HAPAX_DISTINCT
    assert EXPECTED_HAPAX_SORTED == sorted(EXPECTED_HAPAX_SORTED)


def test_config_check_identifier_hapax_dis_exact():
    ids = identifier_stream()
    assert at_frequency(ids, 2) == EXPECTED_DIS_SORTED
    assert len(EXPECTED_DIS_SORTED) == EXPECTED_DIS_DISTINCT
    assert not set(EXPECTED_DIS_SORTED) & set(EXPECTED_HAPAX_SORTED)


def test_config_check_identifier_hapax_repeated_exact():
    freq = frequencies(identifier_stream())
    repeated = [x for x, f in freq.items() if f >= 2]
    assert len(repeated) == EXPECTED_REPEATED_DISTINCT
    assert sum(freq[x] for x in repeated) \
        == EXPECTED_REPEATED_OCCURRENCES
    assert EXPECTED_HAPAX_DISTINCT + EXPECTED_REPEATED_DISTINCT \
        == EXPECTED_DISTINCT


def test_config_check_identifier_hapax_maximum_exact():
    freq = frequencies(identifier_stream())
    assert max(freq.values()) == EXPECTED_MAX_FREQUENCY
    assert at_frequency(identifier_stream(), EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED
    assert all(freq[x] == EXPECTED_MAX_FREQUENCY
               for x in EXPECTED_MAX_SORTED)


def test_config_check_identifier_hapax_distribution_exact():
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


def test_config_check_identifier_hapax_probes():
    ids = ["a", "b", "a", "C", "c", "c", "c"]
    assert frequencies(ids) == {"a": 2, "b": 1, "C": 1, "c": 3}
    assert at_frequency(ids, 1) == ["C", "b"]
    assert at_frequency(ids, 2) == ["a"]
    assert at_frequency(ids, 3) == ["c"]
    assert dict(sorted(Counter(
        frequencies(ids).values()).items())) == {1: 2, 2: 1, 3: 1}


def test_config_check_identifier_hapax_first_last_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_config_check_doc_identifier_hapax_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
