"""Static parity contract (#4034): scripts/kinematics.py identifier-uppercase
distribution/roots vs documented identifier-uppercase anchors.

Pins exact Python 3.12 ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name and
ast.Attribute.attr, every occurrence, in pre-order; uppercase letters are A-Z
characters inside identifiers): total, distinct, no-uppercase occurrence
and distinct counts, total uppercase characters (occurrence and distinct), uppercase-character
distributions (occurrence and distinct-identifier),
uppercase-per-identifier distributions (occurrence and distinct),
first/last identifiers, a SHA-256 digest of the full ordered identifier
stream, and documented ``identifier-uppercase`` anchors in Markdown under
gazebo-dynamic/ (exact empty set; no ``identifier-uppercase`` occurrence).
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
EXPECTED_NO_UPPERCASE_OCC = 169
EXPECTED_NO_UPPERCASE_DISTINCT = 47
EXPECTED_TOTAL_UPPERCASE_CHARS_OCC = 47
EXPECTED_TOTAL_UPPERCASE_CHARS_DISTINCT = 15
EXPECTED_UPPERCASE_CHARS_OCC = {'A': 4, 'B': 2, 'E': 5, 'H': 3, 'I': 3, 'L': 9, 'P': 3, 'R': 5, 'S': 6, 'V': 5, 'Z': 2}
EXPECTED_UPPERCASE_CHARS_DISTINCT = {'A': 1, 'B': 1, 'E': 1, 'H': 1, 'I': 1, 'L': 3, 'P': 1, 'R': 2, 'S': 2, 'V': 1, 'Z': 1}
EXPECTED_PER_OCC = {0: 169, 1: 21, 2: 7, 4: 3}
EXPECTED_PER_DISTINCT = {0: 47, 1: 7, 2: 2, 4: 1}
EXPECTED_FIRST = 'Rb'
EXPECTED_LAST = 'A'
EXPECTED_STREAM_SHA256 = "59e2c30b65cc60c746ee2d3ec7422f71d410052ed8899b0279fb9e86820153e2"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 200


UPPERCASE_LETTERS = set("ABCDEFGHIJKLMNOPQRSTUVWXYZ")


def uppercase_count(identifier):
    return sum(1 for c in identifier if c in UPPERCASE_LETTERS)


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


def uppercase_chars(seq):
    counts = Counter()
    for ident in seq:
        for ch in ident:
            if ch in UPPERCASE_LETTERS:
                counts[ch] += 1
    return dict(sorted(counts.items()))


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"kinematics identifier-uppercase", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-uppercase", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_kinematics_identifier_uppercase_total_distinct_and_no_uppercase_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(1 for x in ids if uppercase_count(x) == 0) \
        == EXPECTED_NO_UPPERCASE_OCC
    assert sum(1 for x in set(ids) if uppercase_count(x) == 0) \
        == EXPECTED_NO_UPPERCASE_DISTINCT
    assert sum(uppercase_count(x) for x in ids) \
        == EXPECTED_TOTAL_UPPERCASE_CHARS_OCC


def test_kinematics_identifier_uppercase_chars_occurrence_exact():
    assert uppercase_chars(identifier_stream()) == EXPECTED_UPPERCASE_CHARS_OCC
    assert sum(EXPECTED_UPPERCASE_CHARS_OCC.values()) \
        == EXPECTED_TOTAL_UPPERCASE_CHARS_OCC


def test_kinematics_identifier_uppercase_chars_distinct_exact():
    ids = identifier_stream()
    assert uppercase_chars(set(ids)) == EXPECTED_UPPERCASE_CHARS_DISTINCT
    for key in EXPECTED_UPPERCASE_CHARS_DISTINCT:
        assert EXPECTED_UPPERCASE_CHARS_DISTINCT[key] \
            <= EXPECTED_UPPERCASE_CHARS_OCC[key]


def test_kinematics_identifier_uppercase_per_identifier_occurrence_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(uppercase_count(x) for x in ids).items())) \
        == EXPECTED_PER_OCC


def test_kinematics_identifier_uppercase_per_identifier_distinct_and_consistent():
    ids = identifier_stream()
    assert dict(sorted(
        Counter(uppercase_count(x) for x in set(ids)).items())) \
        == EXPECTED_PER_DISTINCT
    assert sum(EXPECTED_PER_OCC.values()) == EXPECTED_TOTAL
    assert sum(EXPECTED_PER_DISTINCT.values()) == EXPECTED_DISTINCT
    assert EXPECTED_PER_OCC[0] \
        == EXPECTED_NO_UPPERCASE_OCC
    assert EXPECTED_PER_DISTINCT[0] \
        == EXPECTED_NO_UPPERCASE_DISTINCT
    assert sum(k * v for k, v in EXPECTED_PER_OCC.items()) \
        == EXPECTED_TOTAL_UPPERCASE_CHARS_OCC
    assert sum(k * v for k, v in EXPECTED_PER_DISTINCT.items()) \
        == sum(EXPECTED_UPPERCASE_CHARS_DISTINCT.values())


def test_kinematics_identifier_uppercase_probes():
    assert uppercase_count("ABC") == 3
    assert uppercase_count("abc") == 0
    assert uppercase_count("Delta") == 1
    assert uppercase_count("_init_") == 0
    assert uppercase_count("BCDF") == 4
    assert uppercase_count("A1") == 1


def test_kinematics_identifier_uppercase_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_kinematics_doc_identifier_uppercase_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
