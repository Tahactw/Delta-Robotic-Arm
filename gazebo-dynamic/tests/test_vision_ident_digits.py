"""Static parity contract (#3975): scripts/vision.py identifier-digit
distribution/roots vs documented identifier-digit anchors.

Pins exact Python 3.12 ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name and
ast.Attribute.attr, every occurrence, in pre-order; digits are 0-9
characters inside identifiers): total, distinct, with-digit occurrence
and distinct counts, total digit characters, digit-character
distributions (occurrence and distinct-identifier),
digits-per-identifier distributions (occurrence and distinct),
first/last identifiers, a SHA-256 digest of the full ordered identifier
stream, and documented ``identifier-digit`` anchors in Markdown under
gazebo-dynamic/ (exact empty set; no ``identifier-digit`` occurrence).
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
EXPECTED_WITH_DIGIT_OCC = 31
EXPECTED_WITH_DIGIT_DISTINCT = 7
EXPECTED_TOTAL_DIGIT_CHARS_OCC = 33
EXPECTED_DIGIT_CHARS_OCC = {'0': 2, '2': 24, '4': 2, '6': 2, '8': 3}
EXPECTED_DIGIT_CHARS_DISTINCT = {'0': 1, '2': 4, '4': 1, '6': 1, '8': 1}
EXPECTED_PER_OCC = {0: 1226, 1: 29, 2: 2}
EXPECTED_PER_DISTINCT = {0: 239, 1: 6, 2: 1}
EXPECTED_FIRST = 'CAM_POS'
EXPECTED_LAST = 'out'
EXPECTED_STREAM_SHA256 = "dcfcebc8793be43fcb11a057f8645d4c982b38becb53f52b897fc7461a7fa067"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 1257


def digit_count(identifier):
    return sum(1 for c in identifier if c.isdigit())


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


def digit_chars(seq):
    counts = Counter()
    for ident in seq:
        for ch in ident:
            if ch.isdigit():
                counts[ch] += 1
    return dict(sorted(counts.items()))


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"vision identifier-digit", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-digit", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_vision_identifier_digit_total_distinct_and_with_digit_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(1 for x in ids if digit_count(x) > 0) \
        == EXPECTED_WITH_DIGIT_OCC
    assert sum(1 for x in set(ids) if digit_count(x) > 0) \
        == EXPECTED_WITH_DIGIT_DISTINCT
    assert sum(digit_count(x) for x in ids) \
        == EXPECTED_TOTAL_DIGIT_CHARS_OCC


def test_vision_identifier_digit_chars_occurrence_exact():
    assert digit_chars(identifier_stream()) == EXPECTED_DIGIT_CHARS_OCC
    assert sum(EXPECTED_DIGIT_CHARS_OCC.values()) \
        == EXPECTED_TOTAL_DIGIT_CHARS_OCC


def test_vision_identifier_digit_chars_distinct_exact():
    ids = identifier_stream()
    assert digit_chars(set(ids)) == EXPECTED_DIGIT_CHARS_DISTINCT
    for key in EXPECTED_DIGIT_CHARS_DISTINCT:
        assert EXPECTED_DIGIT_CHARS_DISTINCT[key] \
            <= EXPECTED_DIGIT_CHARS_OCC[key]


def test_vision_identifier_digit_per_identifier_occurrence_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(digit_count(x) for x in ids).items())) \
        == EXPECTED_PER_OCC


def test_vision_identifier_digit_per_identifier_distinct_and_consistent():
    ids = identifier_stream()
    assert dict(sorted(
        Counter(digit_count(x) for x in set(ids)).items())) \
        == EXPECTED_PER_DISTINCT
    assert sum(EXPECTED_PER_OCC.values()) == EXPECTED_TOTAL
    assert sum(EXPECTED_PER_DISTINCT.values()) == EXPECTED_DISTINCT
    assert EXPECTED_TOTAL - EXPECTED_PER_OCC[0] \
        == EXPECTED_WITH_DIGIT_OCC
    assert EXPECTED_DISTINCT - EXPECTED_PER_DISTINCT[0] \
        == EXPECTED_WITH_DIGIT_DISTINCT
    assert sum(k * v for k, v in EXPECTED_PER_OCC.items()) \
        == EXPECTED_TOTAL_DIGIT_CHARS_OCC
    assert sum(k * v for k, v in EXPECTED_PER_DISTINCT.items()) \
        == sum(EXPECTED_DIGIT_CHARS_DISTINCT.values())


def test_vision_identifier_digit_probes():
    assert digit_count("xyz") == 0
    assert digit_count("var1") == 1
    assert digit_count("a1b22") == 3
    assert digit_count("_init_") == 0
    assert digit_count("Delta") == 0
    assert digit_count("x0") == 1


def test_vision_identifier_digit_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_vision_doc_identifier_digit_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
