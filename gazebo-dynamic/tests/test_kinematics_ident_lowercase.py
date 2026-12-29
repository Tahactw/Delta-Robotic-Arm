"""Static parity contract (#4064): scripts/kinematics.py identifier-lowercase
distribution/roots vs documented identifier-lowercase anchors.

Pins exact Python 3.12 ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name and
ast.Attribute.attr, every occurrence, in pre-order; lowercase letters are a-z
characters inside identifiers): total, distinct, no-lowercase occurrence
and distinct counts, total lowercase characters (occurrence and distinct), lowercase-character
distributions (occurrence and distinct-identifier),
lowercase-per-identifier distributions (occurrence and distinct),
first/last identifiers, a SHA-256 digest of the full ordered identifier
stream, and documented ``identifier-lowercase`` anchors in Markdown under
gazebo-dynamic/ (exact empty set; no ``identifier-lowercase`` occurrence).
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
EXPECTED_NO_LOWERCASE_OCC = 19
EXPECTED_NO_LOWERCASE_DISTINCT = 6
EXPECTED_TOTAL_LOWERCASE_CHARS_OCC = 480
EXPECTED_TOTAL_LOWERCASE_CHARS_DISTINCT = 169
EXPECTED_LOWERCASE_CHARS_OCC = {'a': 51, 'b': 14, 'c': 9, 'd': 27, 'e': 33, 'f': 3, 'g': 5, 'h': 16, 'i': 25, 'k': 2, 'l': 15, 'm': 6, 'n': 46, 'o': 15, 'p': 65, 'q': 10, 'r': 54, 's': 27, 't': 14, 'u': 20, 'v': 2, 'w': 3, 'x': 3, 'y': 10, 'z': 5}
EXPECTED_LOWERCASE_CHARS_DISTINCT = {'a': 22, 'b': 6, 'c': 4, 'd': 11, 'e': 16, 'f': 2, 'g': 4, 'h': 4, 'i': 9, 'k': 1, 'l': 7, 'm': 4, 'n': 13, 'o': 6, 'p': 10, 'q': 3, 'r': 17, 's': 11, 't': 8, 'u': 5, 'v': 1, 'w': 1, 'x': 1, 'y': 2, 'z': 1}
EXPECTED_PER_OCC = {0: 19, 1: 67, 2: 47, 3: 20, 4: 12, 5: 17, 6: 9, 7: 1, 8: 7, 9: 1}
EXPECTED_PER_DISTINCT = {0: 6, 1: 17, 2: 6, 3: 6, 4: 6, 5: 6, 6: 6, 7: 1, 8: 2, 9: 1}
EXPECTED_FIRST = 'Rb'
EXPECTED_LAST = 'A'
EXPECTED_STREAM_SHA256 = "59e2c30b65cc60c746ee2d3ec7422f71d410052ed8899b0279fb9e86820153e2"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 200


LOWERCASE_LETTERS = set("abcdefghijklmnopqrstuvwxyz")


def lowercase_count(identifier):
    return sum(1 for c in identifier if c in LOWERCASE_LETTERS)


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


def lowercase_chars(seq):
    counts = Counter()
    for ident in seq:
        for ch in ident:
            if ch in LOWERCASE_LETTERS:
                counts[ch] += 1
    return dict(sorted(counts.items()))


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"kinematics identifier-lowercase", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-lowercase", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_kinematics_identifier_lowercase_total_distinct_and_no_lowercase_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(1 for x in ids if lowercase_count(x) == 0) \
        == EXPECTED_NO_LOWERCASE_OCC
    assert sum(1 for x in set(ids) if lowercase_count(x) == 0) \
        == EXPECTED_NO_LOWERCASE_DISTINCT
    assert sum(lowercase_count(x) for x in ids) \
        == EXPECTED_TOTAL_LOWERCASE_CHARS_OCC


def test_kinematics_identifier_lowercase_chars_occurrence_exact():
    assert lowercase_chars(identifier_stream()) == EXPECTED_LOWERCASE_CHARS_OCC
    assert sum(EXPECTED_LOWERCASE_CHARS_OCC.values()) \
        == EXPECTED_TOTAL_LOWERCASE_CHARS_OCC


def test_kinematics_identifier_lowercase_chars_distinct_exact():
    ids = identifier_stream()
    assert lowercase_chars(set(ids)) == EXPECTED_LOWERCASE_CHARS_DISTINCT
    for key in EXPECTED_LOWERCASE_CHARS_DISTINCT:
        assert EXPECTED_LOWERCASE_CHARS_DISTINCT[key] \
            <= EXPECTED_LOWERCASE_CHARS_OCC[key]


def test_kinematics_identifier_lowercase_per_identifier_occurrence_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(lowercase_count(x) for x in ids).items())) \
        == EXPECTED_PER_OCC


def test_kinematics_identifier_lowercase_per_identifier_distinct_and_consistent():
    ids = identifier_stream()
    assert dict(sorted(
        Counter(lowercase_count(x) for x in set(ids)).items())) \
        == EXPECTED_PER_DISTINCT
    assert sum(EXPECTED_PER_OCC.values()) == EXPECTED_TOTAL
    assert sum(EXPECTED_PER_DISTINCT.values()) == EXPECTED_DISTINCT
    assert EXPECTED_PER_OCC[0] \
        == EXPECTED_NO_LOWERCASE_OCC
    assert EXPECTED_PER_DISTINCT[0] \
        == EXPECTED_NO_LOWERCASE_DISTINCT
    assert sum(k * v for k, v in EXPECTED_PER_OCC.items()) \
        == EXPECTED_TOTAL_LOWERCASE_CHARS_OCC
    assert sum(k * v for k, v in EXPECTED_PER_DISTINCT.items()) \
        == sum(EXPECTED_LOWERCASE_CHARS_DISTINCT.values())


def test_kinematics_identifier_lowercase_probes():
    assert lowercase_count("abc") == 3
    assert lowercase_count("ABC") == 0
    assert lowercase_count("Delta") == 4
    assert lowercase_count("_init_") == 4
    assert lowercase_count("bcdf") == 4
    assert lowercase_count("a1") == 1


def test_kinematics_identifier_lowercase_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_kinematics_doc_identifier_lowercase_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
