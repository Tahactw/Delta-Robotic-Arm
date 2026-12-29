"""Static parity contract (#3914): scripts/kinematics.py identifier-final
distribution/roots vs documented identifier-final anchors.

Pins exact Python 3.12 ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name and
ast.Attribute.attr, every occurrence, in pre-order): total, distinct,
full occurrence-final distribution, distinct-identifier-final
distribution, top5 finals, upper/lower/underscore/digit-final counts,
distinct-final count, first/last identifiers, a SHA-256 digest of the
full ordered identifier stream, and documented ``identifier-final``
anchors in Markdown under gazebo-dynamic/ (exact empty set; no
``identifier-final`` occurrence at all).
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
EXPECTED_OCCURRENCE_FINALS = {'1': 4, '2': 14, 'A': 4, 'B': 2, 'S': 6, '_': 1, 'a': 3, 'b': 7, 'c': 3, 'd': 9, 'e': 13, 'g': 2, 'h': 2, 'i': 11, 'k': 2, 'l': 2, 'm': 1, 'n': 3, 'p': 47, 'q': 2, 'r': 5, 's': 15, 't': 10, 'u': 12, 'v': 2, 'x': 3, 'y': 10, 'z': 5}
EXPECTED_DISTINCT_FINALS = {'1': 1, '2': 4, 'A': 1, 'B': 1, 'S': 2, '_': 1, 'a': 1, 'b': 3, 'c': 1, 'd': 4, 'e': 6, 'g': 2, 'h': 1, 'i': 2, 'k': 1, 'l': 1, 'm': 1, 'n': 1, 'p': 4, 'q': 1, 'r': 1, 's': 5, 't': 5, 'u': 2, 'v': 1, 'x': 1, 'y': 2, 'z': 1}
EXPECTED_UPPER_FINAL = 12
EXPECTED_LOWER_FINAL = 169
EXPECTED_UNDERSCORE_FINAL = 1
EXPECTED_DIGIT_FINAL = 18
EXPECTED_DISTINCT_FINAL_COUNT = 28
EXPECTED_TOP5_FINALS = [['p', 47], ['s', 15], ['2', 14], ['e', 13], ['u', 12]]
EXPECTED_FIRST = 'Rb'
EXPECTED_LAST = 'A'
EXPECTED_STREAM_SHA256 = "59e2c30b65cc60c746ee2d3ec7422f71d410052ed8899b0279fb9e86820153e2"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 200


def final(identifier):
    return identifier[-1]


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
        out += re.findall(r"kinematics identifier-final", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-final", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_kinematics_identifier_final_total_and_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_kinematics_identifier_final_occurrence_distribution_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(final(x) for x in ids).items())) \
        == EXPECTED_OCCURRENCE_FINALS


def test_kinematics_identifier_final_distinct_distribution_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(final(x) for x in set(ids)).items())) \
        == EXPECTED_DISTINCT_FINALS


def test_kinematics_identifier_final_distributions_consistent():
    assert sum(EXPECTED_OCCURRENCE_FINALS.values()) == EXPECTED_TOTAL
    assert sum(EXPECTED_DISTINCT_FINALS.values()) == EXPECTED_DISTINCT
    assert set(EXPECTED_OCCURRENCE_FINALS) \
        == set(EXPECTED_DISTINCT_FINALS)
    assert len(EXPECTED_OCCURRENCE_FINALS) \
        == EXPECTED_DISTINCT_FINAL_COUNT
    for key in EXPECTED_OCCURRENCE_FINALS:
        assert EXPECTED_DISTINCT_FINALS[key] \
            <= EXPECTED_OCCURRENCE_FINALS[key]


def test_kinematics_identifier_final_probes():
    assert final("plain") == "n"
    assert final("_leading") == "g"
    assert final("Upper") == "r"
    assert final("__init__") == "_"
    assert final("var1") == "1"
    assert final("x") == "x"


def test_kinematics_identifier_final_case_counts_and_top5():
    ids = identifier_stream()
    assert sum(1 for x in ids if x[-1].isupper()) \
        == EXPECTED_UPPER_FINAL
    assert sum(1 for x in ids if x[-1].islower()) \
        == EXPECTED_LOWER_FINAL
    assert sum(1 for x in ids if x[-1] == "_") \
        == EXPECTED_UNDERSCORE_FINAL
    assert sum(1 for x in ids if x[-1].isdigit()) \
        == EXPECTED_DIGIT_FINAL
    assert EXPECTED_UPPER_FINAL + EXPECTED_LOWER_FINAL \
        + EXPECTED_UNDERSCORE_FINAL + EXPECTED_DIGIT_FINAL \
        == EXPECTED_TOTAL
    assert sorted(map(tuple, EXPECTED_TOP5_FINALS)) == sorted(
        (k, EXPECTED_OCCURRENCE_FINALS[k])
        for k, _ in EXPECTED_TOP5_FINALS)
    assert [v for _, v in EXPECTED_TOP5_FINALS] == sorted(
        (v for _, v in EXPECTED_TOP5_FINALS), reverse=True)


def test_kinematics_identifier_final_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_kinematics_doc_identifier_final_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
