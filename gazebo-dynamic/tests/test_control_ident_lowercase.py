"""Static parity contract (#4063): scripts/control.py identifier-lowercase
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
SCRIPT = ROOT / "scripts" / "control.py"

EXPECTED_TOTAL = 958
EXPECTED_DISTINCT = 181
EXPECTED_NO_LOWERCASE_OCC = 4
EXPECTED_NO_LOWERCASE_DISTINCT = 2
EXPECTED_TOTAL_LOWERCASE_CHARS_OCC = 4756
EXPECTED_TOTAL_LOWERCASE_CHARS_DISTINCT = 1103
EXPECTED_LOWERCASE_CHARS_OCC = {'a': 467, 'b': 40, 'c': 98, 'd': 210, 'e': 623, 'f': 252, 'g': 45, 'h': 53, 'i': 270, 'j': 47, 'k': 31, 'l': 356, 'm': 138, 'n': 192, 'o': 182, 'p': 191, 'q': 54, 'r': 339, 's': 373, 't': 410, 'u': 164, 'v': 68, 'w': 14, 'x': 74, 'y': 40, 'z': 25}
EXPECTED_LOWERCASE_CHARS_DISTINCT = {'a': 118, 'b': 7, 'c': 33, 'd': 54, 'e': 125, 'f': 21, 'g': 17, 'h': 16, 'i': 69, 'j': 8, 'k': 10, 'l': 50, 'm': 38, 'n': 52, 'o': 63, 'p': 49, 'q': 11, 'r': 103, 's': 66, 't': 103, 'u': 40, 'v': 15, 'w': 5, 'x': 10, 'y': 14, 'z': 6}
EXPECTED_PER_OCC = {0: 4, 1: 120, 2: 65, 3: 96, 4: 270, 5: 91, 6: 88, 7: 50, 8: 60, 9: 35, 10: 6, 11: 12, 12: 18, 13: 30, 14: 1, 15: 6, 16: 3, 17: 1, 18: 1, 25: 1}
EXPECTED_PER_DISTINCT = {0: 2, 1: 18, 2: 11, 3: 24, 4: 18, 5: 17, 6: 20, 7: 15, 8: 13, 9: 14, 10: 4, 11: 5, 12: 7, 13: 5, 14: 1, 15: 3, 16: 1, 17: 1, 18: 1, 25: 1}
EXPECTED_FIRST = 'TORQUE_CAP_NM'
EXPECTED_LAST = 'applied'
EXPECTED_STREAM_SHA256 = "c2a2ef78d2393fe04204c4966c5e272beb6a09db8c789450ed4bf075d947ec06"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 958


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
        out += re.findall(r"control identifier-lowercase", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-lowercase", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_control_identifier_lowercase_total_distinct_and_no_lowercase_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(1 for x in ids if lowercase_count(x) == 0) \
        == EXPECTED_NO_LOWERCASE_OCC
    assert sum(1 for x in set(ids) if lowercase_count(x) == 0) \
        == EXPECTED_NO_LOWERCASE_DISTINCT
    assert sum(lowercase_count(x) for x in ids) \
        == EXPECTED_TOTAL_LOWERCASE_CHARS_OCC


def test_control_identifier_lowercase_chars_occurrence_exact():
    assert lowercase_chars(identifier_stream()) == EXPECTED_LOWERCASE_CHARS_OCC
    assert sum(EXPECTED_LOWERCASE_CHARS_OCC.values()) \
        == EXPECTED_TOTAL_LOWERCASE_CHARS_OCC


def test_control_identifier_lowercase_chars_distinct_exact():
    ids = identifier_stream()
    assert lowercase_chars(set(ids)) == EXPECTED_LOWERCASE_CHARS_DISTINCT
    for key in EXPECTED_LOWERCASE_CHARS_DISTINCT:
        assert EXPECTED_LOWERCASE_CHARS_DISTINCT[key] \
            <= EXPECTED_LOWERCASE_CHARS_OCC[key]


def test_control_identifier_lowercase_per_identifier_occurrence_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(lowercase_count(x) for x in ids).items())) \
        == EXPECTED_PER_OCC


def test_control_identifier_lowercase_per_identifier_distinct_and_consistent():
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


def test_control_identifier_lowercase_probes():
    assert lowercase_count("abc") == 3
    assert lowercase_count("ABC") == 0
    assert lowercase_count("Delta") == 4
    assert lowercase_count("_init_") == 4
    assert lowercase_count("bcdf") == 4
    assert lowercase_count("a1") == 1


def test_control_identifier_lowercase_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_control_doc_identifier_lowercase_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
