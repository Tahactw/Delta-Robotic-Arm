"""Static parity contract (#3883): scripts/control.py identifier-initial
distribution/roots vs documented identifier-initial anchors.

Pins exact Python 3.12 ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name and
ast.Attribute.attr, every occurrence, in pre-order): total, distinct,
full occurrence-initial distribution, distinct-identifier-initial
distribution, top5 initials, upper/lower/underscore-initial counts,
distinct-initial count, first/last identifiers, a SHA-256 digest of the
full ordered identifier stream, and documented ``identifier-initial``
anchors in Markdown under gazebo-dynamic/ (exact empty set; no
``identifier-initial`` occurrence at all).
Stdlib only; target script is parsed as text, never imported/executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"

EXPECTED_TOTAL = 958
EXPECTED_DISTINCT = 181
EXPECTED_OCCURRENCE_INITIALS = {'A': 1, 'B': 1, 'D': 1, 'F': 2, 'P': 2, 'S': 2, 'T': 5, 'V': 13, '_': 84, 'a': 51, 'b': 6, 'c': 49, 'd': 75, 'e': 26, 'f': 30, 'g': 8, 'h': 3, 'i': 23, 'j': 27, 'k': 16, 'l': 23, 'm': 30, 'n': 11, 'o': 8, 'p': 53, 'q': 16, 'r': 25, 's': 193, 't': 90, 'u': 15, 'v': 51, 'x': 11, 'y': 2, 'z': 5}
EXPECTED_DISTINCT_INITIALS = {'A': 1, 'B': 1, 'D': 1, 'F': 1, 'P': 2, 'S': 1, 'T': 3, 'V': 1, '_': 15, 'a': 9, 'b': 1, 'c': 13, 'd': 10, 'e': 6, 'f': 3, 'g': 5, 'h': 1, 'i': 9, 'j': 4, 'k': 4, 'l': 5, 'm': 6, 'n': 3, 'o': 2, 'p': 14, 'q': 4, 'r': 10, 's': 13, 't': 19, 'u': 5, 'v': 6, 'x': 1, 'y': 1, 'z': 1}
EXPECTED_UPPER_INITIAL = 27
EXPECTED_LOWER_INITIAL = 847
EXPECTED_UNDERSCORE_INITIAL = 84
EXPECTED_DISTINCT_INITIAL_COUNT = 34
EXPECTED_TOP5_INITIALS = [['s', 193], ['t', 90], ['_', 84], ['d', 75], ['p', 53]]
EXPECTED_FIRST = 'TORQUE_CAP_NM'
EXPECTED_LAST = 'applied'
EXPECTED_STREAM_SHA256 = "c2a2ef78d2393fe04204c4966c5e272beb6a09db8c789450ed4bf075d947ec06"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 958


def initial(identifier):
    return identifier[0]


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
        for child in ast.iter_child_nodes(node):
            walk(child)

    walk(tree)
    return out


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"control identifier-initial", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-initial", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_control_identifier_initial_total_and_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_control_identifier_initial_occurrence_distribution_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(initial(x) for x in ids).items()))         == EXPECTED_OCCURRENCE_INITIALS


def test_control_identifier_initial_distinct_distribution_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(initial(x) for x in set(ids)).items()))         == EXPECTED_DISTINCT_INITIALS


def test_control_identifier_initial_distributions_consistent():
    assert sum(EXPECTED_OCCURRENCE_INITIALS.values()) == EXPECTED_TOTAL
    assert sum(EXPECTED_DISTINCT_INITIALS.values()) == EXPECTED_DISTINCT
    assert set(EXPECTED_OCCURRENCE_INITIALS)         == set(EXPECTED_DISTINCT_INITIALS)
    assert len(EXPECTED_OCCURRENCE_INITIALS)         == EXPECTED_DISTINCT_INITIAL_COUNT
    for key in EXPECTED_OCCURRENCE_INITIALS:
        assert EXPECTED_DISTINCT_INITIALS[key]             <= EXPECTED_OCCURRENCE_INITIALS[key]


def test_control_identifier_initial_probes():
    assert initial("plain") == "p"
    assert initial("_leading") == "_"
    assert initial("Upper") == "U"
    assert initial("__init__") == "_"
    assert initial("x") == "x"


def test_control_identifier_initial_case_counts_and_top5():
    ids = identifier_stream()
    assert sum(1 for x in ids if x[0].isupper())         == EXPECTED_UPPER_INITIAL
    assert sum(1 for x in ids if x[0].islower())         == EXPECTED_LOWER_INITIAL
    assert sum(1 for x in ids if x[0] == "_")         == EXPECTED_UNDERSCORE_INITIAL
    assert EXPECTED_UPPER_INITIAL + EXPECTED_LOWER_INITIAL         + EXPECTED_UNDERSCORE_INITIAL == EXPECTED_TOTAL
    assert sorted(map(tuple, EXPECTED_TOP5_INITIALS)) == sorted(
        (k, EXPECTED_OCCURRENCE_INITIALS[k])
        for k, _ in EXPECTED_TOP5_INITIALS)
    assert [v for _, v in EXPECTED_TOP5_INITIALS] == sorted(
        (v for _, v in EXPECTED_TOP5_INITIALS), reverse=True)


def test_control_identifier_initial_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest()         == EXPECTED_STREAM_SHA256


def test_control_doc_identifier_initial_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors())         == EXPECTED_PARITY_GAP
