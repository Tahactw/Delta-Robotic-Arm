"""Static parity contract (#3884): scripts/kinematics.py identifier-initial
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
SCRIPT = ROOT / "scripts" / "kinematics.py"

EXPECTED_TOTAL = 200
EXPECTED_DISTINCT = 57
EXPECTED_OCCURRENCE_INITIALS = {'A': 4, 'L': 9, 'P': 3, 'R': 5, 'S': 3, 'V': 5, 'Z': 2, '_': 1, 'a': 19, 'b': 6, 'c': 8, 'd': 18, 'e': 8, 'f': 1, 'h': 7, 'i': 7, 'l': 1, 'm': 3, 'n': 29, 'p': 28, 'q': 8, 'r': 8, 's': 6, 't': 2, 'u': 7, 'v': 2}
EXPECTED_DISTINCT_INITIALS = {'A': 1, 'L': 3, 'P': 1, 'R': 2, 'S': 1, 'V': 1, 'Z': 1, '_': 1, 'a': 7, 'b': 2, 'c': 3, 'd': 5, 'e': 3, 'f': 1, 'h': 2, 'i': 3, 'l': 1, 'm': 1, 'n': 3, 'p': 4, 'q': 2, 'r': 3, 's': 3, 't': 1, 'u': 1, 'v': 1}
EXPECTED_UPPER_INITIAL = 31
EXPECTED_LOWER_INITIAL = 168
EXPECTED_UNDERSCORE_INITIAL = 1
EXPECTED_DISTINCT_INITIAL_COUNT = 26
EXPECTED_TOP5_INITIALS = [['n', 29], ['p', 28], ['a', 19], ['d', 18], ['L', 9]]
EXPECTED_FIRST = 'Rb'
EXPECTED_LAST = 'A'
EXPECTED_STREAM_SHA256 = "59e2c30b65cc60c746ee2d3ec7422f71d410052ed8899b0279fb9e86820153e2"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 200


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
        out += re.findall(r"kinematics identifier-initial", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-initial", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_kinematics_identifier_initial_total_and_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_kinematics_identifier_initial_occurrence_distribution_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(initial(x) for x in ids).items()))         == EXPECTED_OCCURRENCE_INITIALS


def test_kinematics_identifier_initial_distinct_distribution_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(initial(x) for x in set(ids)).items()))         == EXPECTED_DISTINCT_INITIALS


def test_kinematics_identifier_initial_distributions_consistent():
    assert sum(EXPECTED_OCCURRENCE_INITIALS.values()) == EXPECTED_TOTAL
    assert sum(EXPECTED_DISTINCT_INITIALS.values()) == EXPECTED_DISTINCT
    assert set(EXPECTED_OCCURRENCE_INITIALS)         == set(EXPECTED_DISTINCT_INITIALS)
    assert len(EXPECTED_OCCURRENCE_INITIALS)         == EXPECTED_DISTINCT_INITIAL_COUNT
    for key in EXPECTED_OCCURRENCE_INITIALS:
        assert EXPECTED_DISTINCT_INITIALS[key]             <= EXPECTED_OCCURRENCE_INITIALS[key]


def test_kinematics_identifier_initial_probes():
    assert initial("plain") == "p"
    assert initial("_leading") == "_"
    assert initial("Upper") == "U"
    assert initial("__init__") == "_"
    assert initial("x") == "x"


def test_kinematics_identifier_initial_case_counts_and_top5():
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


def test_kinematics_identifier_initial_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest()         == EXPECTED_STREAM_SHA256


def test_kinematics_doc_identifier_initial_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors())         == EXPECTED_PARITY_GAP
