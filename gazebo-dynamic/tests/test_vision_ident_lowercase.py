"""Static parity contract (#4065): scripts/vision.py identifier-lowercase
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
SCRIPT = ROOT / "scripts" / "vision.py"

EXPECTED_TOTAL = 1257
EXPECTED_DISTINCT = 246
EXPECTED_NO_LOWERCASE_OCC = 65
EXPECTED_NO_LOWERCASE_DISTINCT = 21
EXPECTED_TOTAL_LOWERCASE_CHARS_OCC = 4963
EXPECTED_TOTAL_LOWERCASE_CHARS_DISTINCT = 1247
EXPECTED_LOWERCASE_CHARS_OCC = {'a': 393, 'b': 50, 'c': 166, 'd': 259, 'e': 523, 'f': 180, 'g': 130, 'h': 130, 'i': 249, 'k': 44, 'l': 254, 'm': 204, 'n': 243, 'o': 236, 'p': 198, 'q': 1, 'r': 385, 's': 441, 't': 479, 'u': 128, 'v': 85, 'w': 32, 'x': 89, 'y': 58, 'z': 6}
EXPECTED_LOWERCASE_CHARS_DISTINCT = {'a': 106, 'b': 14, 'c': 50, 'd': 61, 'e': 134, 'f': 24, 'g': 34, 'h': 27, 'i': 77, 'k': 9, 'l': 53, 'm': 55, 'n': 70, 'o': 70, 'p': 41, 'q': 1, 'r': 99, 's': 99, 't': 108, 'u': 38, 'v': 19, 'w': 13, 'x': 25, 'y': 18, 'z': 2}
EXPECTED_PER_OCC = {0: 65, 1: 168, 2: 256, 3: 157, 4: 185, 5: 121, 6: 117, 7: 39, 8: 43, 9: 41, 10: 11, 11: 27, 12: 12, 13: 5, 14: 1, 15: 1, 16: 5, 18: 3}
EXPECTED_PER_DISTINCT = {0: 21, 1: 17, 2: 30, 3: 26, 4: 27, 5: 26, 6: 30, 7: 12, 8: 13, 9: 15, 10: 7, 11: 9, 12: 6, 13: 1, 14: 1, 15: 1, 16: 2, 18: 2}
EXPECTED_FIRST = 'CAM_POS'
EXPECTED_LAST = 'out'
EXPECTED_STREAM_SHA256 = "dcfcebc8793be43fcb11a057f8645d4c982b38becb53f52b897fc7461a7fa067"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 1257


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
        out += re.findall(r"vision identifier-lowercase", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-lowercase", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_vision_identifier_lowercase_total_distinct_and_no_lowercase_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(1 for x in ids if lowercase_count(x) == 0) \
        == EXPECTED_NO_LOWERCASE_OCC
    assert sum(1 for x in set(ids) if lowercase_count(x) == 0) \
        == EXPECTED_NO_LOWERCASE_DISTINCT
    assert sum(lowercase_count(x) for x in ids) \
        == EXPECTED_TOTAL_LOWERCASE_CHARS_OCC


def test_vision_identifier_lowercase_chars_occurrence_exact():
    assert lowercase_chars(identifier_stream()) == EXPECTED_LOWERCASE_CHARS_OCC
    assert sum(EXPECTED_LOWERCASE_CHARS_OCC.values()) \
        == EXPECTED_TOTAL_LOWERCASE_CHARS_OCC


def test_vision_identifier_lowercase_chars_distinct_exact():
    ids = identifier_stream()
    assert lowercase_chars(set(ids)) == EXPECTED_LOWERCASE_CHARS_DISTINCT
    for key in EXPECTED_LOWERCASE_CHARS_DISTINCT:
        assert EXPECTED_LOWERCASE_CHARS_DISTINCT[key] \
            <= EXPECTED_LOWERCASE_CHARS_OCC[key]


def test_vision_identifier_lowercase_per_identifier_occurrence_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(lowercase_count(x) for x in ids).items())) \
        == EXPECTED_PER_OCC


def test_vision_identifier_lowercase_per_identifier_distinct_and_consistent():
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


def test_vision_identifier_lowercase_probes():
    assert lowercase_count("abc") == 3
    assert lowercase_count("ABC") == 0
    assert lowercase_count("Delta") == 4
    assert lowercase_count("_init_") == 4
    assert lowercase_count("bcdf") == 4
    assert lowercase_count("a1") == 1


def test_vision_identifier_lowercase_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_vision_doc_identifier_lowercase_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
