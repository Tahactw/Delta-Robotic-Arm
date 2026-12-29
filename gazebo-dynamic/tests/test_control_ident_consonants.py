"""Static parity contract (#4003): scripts/control.py identifier-consonant
distribution/roots vs documented identifier-consonant anchors.

Pins exact Python 3.12 ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name and
ast.Attribute.attr, every occurrence, in pre-order; consonants are bcdfghjklmnpqrstvwxyz case-insensitive
characters inside identifiers): total, distinct, no-consonant occurrence
and distinct counts, total consonant characters, consonant-character
distributions (occurrence and distinct-identifier),
consonants-per-identifier distributions (occurrence and distinct),
first/last identifiers, a SHA-256 digest of the full ordered identifier
stream, and documented ``identifier-consonant`` anchors in Markdown under
gazebo-dynamic/ (exact empty set; no ``identifier-consonant`` occurrence).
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
EXPECTED_NO_CONSONANT_OCC = 18
EXPECTED_NO_CONSONANT_DISTINCT = 4
EXPECTED_TOTAL_CONSONANT_CHARS_OCC = 3106
EXPECTED_CONSONANT_CHARS_OCC = {'b': 41, 'c': 105, 'd': 211, 'f': 254, 'g': 45, 'h': 53, 'j': 47, 'k': 31, 'l': 357, 'm': 142, 'n': 195, 'p': 201, 'q': 57, 'r': 342, 's': 376, 't': 415, 'v': 81, 'w': 14, 'x': 74, 'y': 40, 'z': 25}
EXPECTED_CONSONANT_CHARS_DISTINCT = {'b': 8, 'c': 37, 'd': 55, 'f': 22, 'g': 17, 'h': 16, 'j': 8, 'k': 10, 'l': 51, 'm': 40, 'n': 53, 'p': 55, 'q': 12, 'r': 104, 's': 68, 't': 106, 'v': 16, 'w': 5, 'x': 10, 'y': 14, 'z': 6}
EXPECTED_PER_OCC = {0: 18, 1: 125, 2: 181, 3: 319, 4: 120, 5: 95, 6: 46, 7: 25, 8: 21, 9: 2, 10: 2, 11: 2, 13: 1, 15: 1}
EXPECTED_PER_DISTINCT = {0: 4, 1: 21, 2: 34, 3: 31, 4: 29, 5: 22, 6: 12, 7: 11, 8: 11, 9: 1, 10: 2, 11: 1, 13: 1, 15: 1}
EXPECTED_FIRST = 'TORQUE_CAP_NM'
EXPECTED_LAST = 'applied'
EXPECTED_STREAM_SHA256 = "c2a2ef78d2393fe04204c4966c5e272beb6a09db8c789450ed4bf075d947ec06"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 958


CONSONANTS = set("bcdfghjklmnpqrstvwxyz")


def consonant_count(identifier):
    return sum(1 for c in identifier.lower() if c in CONSONANTS)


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


def consonant_chars(seq):
    counts = Counter()
    for ident in seq:
        for ch in ident:
            if ch.lower() in CONSONANTS:
                counts[ch.lower()] += 1
    return dict(sorted(counts.items()))


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"control identifier-consonant", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-consonant", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_control_identifier_consonant_total_distinct_and_no_consonant_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(1 for x in ids if consonant_count(x) == 0) \
        == EXPECTED_NO_CONSONANT_OCC
    assert sum(1 for x in set(ids) if consonant_count(x) == 0) \
        == EXPECTED_NO_CONSONANT_DISTINCT
    assert sum(consonant_count(x) for x in ids) \
        == EXPECTED_TOTAL_CONSONANT_CHARS_OCC


def test_control_identifier_consonant_chars_occurrence_exact():
    assert consonant_chars(identifier_stream()) == EXPECTED_CONSONANT_CHARS_OCC
    assert sum(EXPECTED_CONSONANT_CHARS_OCC.values()) \
        == EXPECTED_TOTAL_CONSONANT_CHARS_OCC


def test_control_identifier_consonant_chars_distinct_exact():
    ids = identifier_stream()
    assert consonant_chars(set(ids)) == EXPECTED_CONSONANT_CHARS_DISTINCT
    for key in EXPECTED_CONSONANT_CHARS_DISTINCT:
        assert EXPECTED_CONSONANT_CHARS_DISTINCT[key] \
            <= EXPECTED_CONSONANT_CHARS_OCC[key]


def test_control_identifier_consonant_per_identifier_occurrence_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(consonant_count(x) for x in ids).items())) \
        == EXPECTED_PER_OCC


def test_control_identifier_consonant_per_identifier_distinct_and_consistent():
    ids = identifier_stream()
    assert dict(sorted(
        Counter(consonant_count(x) for x in set(ids)).items())) \
        == EXPECTED_PER_DISTINCT
    assert sum(EXPECTED_PER_OCC.values()) == EXPECTED_TOTAL
    assert sum(EXPECTED_PER_DISTINCT.values()) == EXPECTED_DISTINCT
    assert EXPECTED_PER_OCC[0] \
        == EXPECTED_NO_CONSONANT_OCC
    assert EXPECTED_PER_DISTINCT[0] \
        == EXPECTED_NO_CONSONANT_DISTINCT
    assert sum(k * v for k, v in EXPECTED_PER_OCC.items()) \
        == EXPECTED_TOTAL_CONSONANT_CHARS_OCC
    assert sum(k * v for k, v in EXPECTED_PER_DISTINCT.items()) \
        == sum(EXPECTED_CONSONANT_CHARS_DISTINCT.values())


def test_control_identifier_consonant_probes():
    assert consonant_count("xyz") == 3
    assert consonant_count("aeiou") == 0
    assert consonant_count("Delta") == 3
    assert consonant_count("_init_") == 2
    assert consonant_count("BCDF") == 4
    assert consonant_count("a1") == 0


def test_control_identifier_consonant_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_control_doc_identifier_consonant_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
