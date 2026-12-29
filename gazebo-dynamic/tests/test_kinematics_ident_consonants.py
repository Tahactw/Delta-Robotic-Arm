"""Static parity contract (#4004): scripts/kinematics.py identifier-consonant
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
SCRIPT = ROOT / "scripts" / "kinematics.py"

EXPECTED_TOTAL = 200
EXPECTED_DISTINCT = 57
EXPECTED_NO_CONSONANT_OCC = 21
EXPECTED_NO_CONSONANT_DISTINCT = 5
EXPECTED_TOTAL_CONSONANT_CHARS_OCC = 371
EXPECTED_CONSONANT_CHARS_OCC = {'b': 16, 'c': 9, 'd': 27, 'f': 3, 'g': 5, 'h': 19, 'k': 2, 'l': 24, 'm': 6, 'n': 46, 'p': 68, 'q': 10, 'r': 59, 's': 33, 't': 14, 'v': 7, 'w': 3, 'x': 3, 'y': 10, 'z': 7}
EXPECTED_CONSONANT_CHARS_DISTINCT = {'b': 7, 'c': 4, 'd': 11, 'f': 2, 'g': 4, 'h': 5, 'k': 1, 'l': 10, 'm': 4, 'n': 13, 'p': 11, 'q': 3, 'r': 19, 's': 13, 't': 8, 'v': 2, 'w': 1, 'x': 1, 'y': 2, 'z': 2}
EXPECTED_PER_OCC = {0: 21, 1: 62, 2: 71, 3: 22, 4: 19, 5: 5}
EXPECTED_PER_DISTINCT = {0: 5, 1: 16, 2: 15, 3: 8, 4: 12, 5: 1}
EXPECTED_FIRST = 'Rb'
EXPECTED_LAST = 'A'
EXPECTED_STREAM_SHA256 = "59e2c30b65cc60c746ee2d3ec7422f71d410052ed8899b0279fb9e86820153e2"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 200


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
        out += re.findall(r"kinematics identifier-consonant", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-consonant", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_kinematics_identifier_consonant_total_distinct_and_no_consonant_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(1 for x in ids if consonant_count(x) == 0) \
        == EXPECTED_NO_CONSONANT_OCC
    assert sum(1 for x in set(ids) if consonant_count(x) == 0) \
        == EXPECTED_NO_CONSONANT_DISTINCT
    assert sum(consonant_count(x) for x in ids) \
        == EXPECTED_TOTAL_CONSONANT_CHARS_OCC


def test_kinematics_identifier_consonant_chars_occurrence_exact():
    assert consonant_chars(identifier_stream()) == EXPECTED_CONSONANT_CHARS_OCC
    assert sum(EXPECTED_CONSONANT_CHARS_OCC.values()) \
        == EXPECTED_TOTAL_CONSONANT_CHARS_OCC


def test_kinematics_identifier_consonant_chars_distinct_exact():
    ids = identifier_stream()
    assert consonant_chars(set(ids)) == EXPECTED_CONSONANT_CHARS_DISTINCT
    for key in EXPECTED_CONSONANT_CHARS_DISTINCT:
        assert EXPECTED_CONSONANT_CHARS_DISTINCT[key] \
            <= EXPECTED_CONSONANT_CHARS_OCC[key]


def test_kinematics_identifier_consonant_per_identifier_occurrence_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(consonant_count(x) for x in ids).items())) \
        == EXPECTED_PER_OCC


def test_kinematics_identifier_consonant_per_identifier_distinct_and_consistent():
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


def test_kinematics_identifier_consonant_probes():
    assert consonant_count("xyz") == 3
    assert consonant_count("aeiou") == 0
    assert consonant_count("Delta") == 3
    assert consonant_count("_init_") == 2
    assert consonant_count("BCDF") == 4
    assert consonant_count("a1") == 0


def test_kinematics_identifier_consonant_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_kinematics_doc_identifier_consonant_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
