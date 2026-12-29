"""Static parity contract (#4005): scripts/vision.py identifier-consonant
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
SCRIPT = ROOT / "scripts" / "vision.py"

EXPECTED_TOTAL = 1257
EXPECTED_DISTINCT = 246
EXPECTED_NO_CONSONANT_OCC = 13
EXPECTED_NO_CONSONANT_DISTINCT = 2
EXPECTED_TOTAL_CONSONANT_CHARS_OCC = 3726
EXPECTED_CONSONANT_CHARS_OCC = {'b': 62, 'c': 196, 'd': 267, 'f': 193, 'g': 138, 'h': 143, 'k': 44, 'l': 260, 'm': 240, 'n': 258, 'p': 228, 'q': 1, 'r': 410, 's': 472, 't': 499, 'v': 93, 'w': 36, 'x': 107, 'y': 63, 'z': 16}
EXPECTED_CONSONANT_CHARS_DISTINCT = {'b': 18, 'c': 59, 'd': 65, 'f': 28, 'g': 38, 'h': 34, 'k': 9, 'l': 57, 'm': 69, 'n': 79, 'p': 51, 'q': 1, 'r': 115, 's': 109, 't': 117, 'v': 23, 'w': 14, 'x': 32, 'y': 20, 'z': 5}
EXPECTED_PER_OCC = {0: 13, 1: 255, 2: 362, 3: 269, 4: 152, 5: 77, 6: 48, 7: 26, 8: 31, 9: 13, 10: 9, 11: 2}
EXPECTED_PER_DISTINCT = {0: 2, 1: 28, 2: 59, 3: 39, 4: 41, 5: 24, 6: 17, 7: 13, 8: 12, 9: 5, 10: 4, 11: 2}
EXPECTED_FIRST = 'CAM_POS'
EXPECTED_LAST = 'out'
EXPECTED_STREAM_SHA256 = "dcfcebc8793be43fcb11a057f8645d4c982b38becb53f52b897fc7461a7fa067"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 1257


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
        out += re.findall(r"vision identifier-consonant", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-consonant", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_vision_identifier_consonant_total_distinct_and_no_consonant_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(1 for x in ids if consonant_count(x) == 0) \
        == EXPECTED_NO_CONSONANT_OCC
    assert sum(1 for x in set(ids) if consonant_count(x) == 0) \
        == EXPECTED_NO_CONSONANT_DISTINCT
    assert sum(consonant_count(x) for x in ids) \
        == EXPECTED_TOTAL_CONSONANT_CHARS_OCC


def test_vision_identifier_consonant_chars_occurrence_exact():
    assert consonant_chars(identifier_stream()) == EXPECTED_CONSONANT_CHARS_OCC
    assert sum(EXPECTED_CONSONANT_CHARS_OCC.values()) \
        == EXPECTED_TOTAL_CONSONANT_CHARS_OCC


def test_vision_identifier_consonant_chars_distinct_exact():
    ids = identifier_stream()
    assert consonant_chars(set(ids)) == EXPECTED_CONSONANT_CHARS_DISTINCT
    for key in EXPECTED_CONSONANT_CHARS_DISTINCT:
        assert EXPECTED_CONSONANT_CHARS_DISTINCT[key] \
            <= EXPECTED_CONSONANT_CHARS_OCC[key]


def test_vision_identifier_consonant_per_identifier_occurrence_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(consonant_count(x) for x in ids).items())) \
        == EXPECTED_PER_OCC


def test_vision_identifier_consonant_per_identifier_distinct_and_consistent():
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


def test_vision_identifier_consonant_probes():
    assert consonant_count("xyz") == 3
    assert consonant_count("aeiou") == 0
    assert consonant_count("Delta") == 3
    assert consonant_count("_init_") == 2
    assert consonant_count("BCDF") == 4
    assert consonant_count("a1") == 0


def test_vision_identifier_consonant_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_vision_doc_identifier_consonant_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
