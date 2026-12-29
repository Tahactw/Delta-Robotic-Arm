"""Static parity contract (#3915): scripts/vision.py identifier-final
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
SCRIPT = ROOT / "scripts" / "vision.py"

EXPECTED_TOTAL = 1257
EXPECTED_DISTINCT = 246
EXPECTED_OCCURRENCE_FINALS = {'0': 2, '2': 22, '4': 2, '8': 3, 'E': 1, 'H': 3, 'L': 1, 'M': 7, 'N': 1, 'R': 2, 'S': 13, 'T': 5, 'V': 4, 'W': 4, 'X': 9, 'Y': 5, 'Z': 6, '_': 6, 'a': 23, 'c': 16, 'd': 118, 'e': 73, 'f': 88, 'g': 36, 'h': 47, 'i': 41, 'k': 16, 'l': 10, 'm': 28, 'n': 62, 'o': 13, 'p': 59, 'r': 109, 's': 138, 't': 145, 'u': 9, 'v': 24, 'w': 20, 'x': 50, 'y': 32, 'z': 4}
EXPECTED_DISTINCT_FINALS = {'0': 1, '2': 3, '4': 1, '8': 1, 'E': 1, 'H': 1, 'L': 1, 'M': 3, 'N': 1, 'R': 1, 'S': 2, 'T': 2, 'V': 2, 'W': 1, 'X': 2, 'Y': 2, 'Z': 1, '_': 2, 'a': 6, 'c': 2, 'd': 20, 'e': 23, 'f': 3, 'g': 8, 'h': 6, 'i': 5, 'k': 3, 'l': 5, 'm': 9, 'n': 13, 'o': 2, 'p': 5, 'r': 17, 's': 34, 't': 24, 'u': 1, 'v': 4, 'w': 6, 'x': 11, 'y': 10, 'z': 1}
EXPECTED_UPPER_FINAL = 61
EXPECTED_LOWER_FINAL = 1161
EXPECTED_UNDERSCORE_FINAL = 6
EXPECTED_DIGIT_FINAL = 29
EXPECTED_DISTINCT_FINAL_COUNT = 41
EXPECTED_TOP5_FINALS = [['t', 145], ['s', 138], ['d', 118], ['r', 109], ['f', 88]]
EXPECTED_FIRST = 'CAM_POS'
EXPECTED_LAST = 'out'
EXPECTED_STREAM_SHA256 = "dcfcebc8793be43fcb11a057f8645d4c982b38becb53f52b897fc7461a7fa067"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 1257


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
        out += re.findall(r"vision identifier-final", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-final", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_vision_identifier_final_total_and_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_vision_identifier_final_occurrence_distribution_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(final(x) for x in ids).items())) \
        == EXPECTED_OCCURRENCE_FINALS


def test_vision_identifier_final_distinct_distribution_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(final(x) for x in set(ids)).items())) \
        == EXPECTED_DISTINCT_FINALS


def test_vision_identifier_final_distributions_consistent():
    assert sum(EXPECTED_OCCURRENCE_FINALS.values()) == EXPECTED_TOTAL
    assert sum(EXPECTED_DISTINCT_FINALS.values()) == EXPECTED_DISTINCT
    assert set(EXPECTED_OCCURRENCE_FINALS) \
        == set(EXPECTED_DISTINCT_FINALS)
    assert len(EXPECTED_OCCURRENCE_FINALS) \
        == EXPECTED_DISTINCT_FINAL_COUNT
    for key in EXPECTED_OCCURRENCE_FINALS:
        assert EXPECTED_DISTINCT_FINALS[key] \
            <= EXPECTED_OCCURRENCE_FINALS[key]


def test_vision_identifier_final_probes():
    assert final("plain") == "n"
    assert final("_leading") == "g"
    assert final("Upper") == "r"
    assert final("__init__") == "_"
    assert final("var1") == "1"
    assert final("x") == "x"


def test_vision_identifier_final_case_counts_and_top5():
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


def test_vision_identifier_final_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_vision_doc_identifier_final_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
