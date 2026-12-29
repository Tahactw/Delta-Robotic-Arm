"""Static parity contract (#3885): scripts/vision.py identifier-initial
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
SCRIPT = ROOT / "scripts" / "vision.py"

EXPECTED_TOTAL = 1257
EXPECTED_DISTINCT = 246
EXPECTED_OCCURRENCE_INITIALS = {'C': 22, 'F': 9, 'G': 1, 'H': 8, 'M': 17, 'R': 2, 'T': 1, 'V': 1, 'W': 4, '_': 16, 'a': 60, 'b': 22, 'c': 76, 'd': 101, 'e': 36, 'f': 58, 'g': 54, 'h': 63, 'i': 28, 'k': 6, 'l': 53, 'm': 95, 'n': 34, 'o': 17, 'p': 52, 'r': 31, 's': 157, 't': 128, 'u': 38, 'v': 30, 'w': 9, 'x': 14, 'y': 10, 'z': 4}
EXPECTED_DISTINCT_INITIALS = {'C': 5, 'F': 2, 'G': 1, 'H': 3, 'M': 8, 'R': 2, 'T': 1, 'V': 1, 'W': 1, '_': 7, 'a': 15, 'b': 9, 'c': 17, 'd': 12, 'e': 8, 'f': 9, 'g': 8, 'h': 11, 'i': 5, 'k': 1, 'l': 9, 'm': 19, 'n': 6, 'o': 2, 'p': 13, 'r': 10, 's': 24, 't': 12, 'u': 8, 'v': 6, 'w': 4, 'x': 3, 'y': 3, 'z': 1}
EXPECTED_UPPER_INITIAL = 65
EXPECTED_LOWER_INITIAL = 1176
EXPECTED_UNDERSCORE_INITIAL = 16
EXPECTED_DISTINCT_INITIAL_COUNT = 34
EXPECTED_TOP5_INITIALS = [['s', 157], ['t', 128], ['d', 101], ['m', 95], ['c', 76]]
EXPECTED_FIRST = 'CAM_POS'
EXPECTED_LAST = 'out'
EXPECTED_STREAM_SHA256 = "dcfcebc8793be43fcb11a057f8645d4c982b38becb53f52b897fc7461a7fa067"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 1257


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
        out += re.findall(r"vision identifier-initial", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-initial", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_vision_identifier_initial_total_and_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_vision_identifier_initial_occurrence_distribution_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(initial(x) for x in ids).items()))         == EXPECTED_OCCURRENCE_INITIALS


def test_vision_identifier_initial_distinct_distribution_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(initial(x) for x in set(ids)).items()))         == EXPECTED_DISTINCT_INITIALS


def test_vision_identifier_initial_distributions_consistent():
    assert sum(EXPECTED_OCCURRENCE_INITIALS.values()) == EXPECTED_TOTAL
    assert sum(EXPECTED_DISTINCT_INITIALS.values()) == EXPECTED_DISTINCT
    assert set(EXPECTED_OCCURRENCE_INITIALS)         == set(EXPECTED_DISTINCT_INITIALS)
    assert len(EXPECTED_OCCURRENCE_INITIALS)         == EXPECTED_DISTINCT_INITIAL_COUNT
    for key in EXPECTED_OCCURRENCE_INITIALS:
        assert EXPECTED_DISTINCT_INITIALS[key]             <= EXPECTED_OCCURRENCE_INITIALS[key]


def test_vision_identifier_initial_probes():
    assert initial("plain") == "p"
    assert initial("_leading") == "_"
    assert initial("Upper") == "U"
    assert initial("__init__") == "_"
    assert initial("x") == "x"


def test_vision_identifier_initial_case_counts_and_top5():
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


def test_vision_identifier_initial_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest()         == EXPECTED_STREAM_SHA256


def test_vision_doc_identifier_initial_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors())         == EXPECTED_PARITY_GAP
