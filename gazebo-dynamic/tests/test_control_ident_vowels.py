"""Static parity contract (#3943): scripts/control.py identifier-vowel
distribution/roots vs documented identifier-vowel anchors.

Pins exact Python 3.12 ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name and
ast.Attribute.attr, every occurrence, in pre-order; vowels are aeiouAEIOU
counted case-insensitively): total, distinct, no-vowel occurrence and
distinct counts, total vowel characters, vowel-character distributions
(occurrence and distinct-identifier), vowels-per-identifier distributions
(occurrence and distinct), first/last identifiers, a SHA-256 digest of
the full ordered identifier stream, and documented ``identifier-vowel``
anchors in Markdown under gazebo-dynamic/ (exact empty set; no
``identifier-vowel`` occurrence at all).
Stdlib only; target script is parsed as text, never imported/executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
VOWELS = "aeiou"

EXPECTED_TOTAL = 958
EXPECTED_DISTINCT = 181
EXPECTED_NO_VOWEL_OCC = 161
EXPECTED_NO_VOWEL_DISTINCT = 26
EXPECTED_TOTAL_VOWEL_CHARS_OCC = 1733
EXPECTED_VOWEL_CHARS_OCC = {'a': 471, 'e': 640, 'i': 270, 'o': 185, 'u': 167}
EXPECTED_VOWEL_CHARS_DISTINCT = {'a': 120, 'e': 128, 'i': 69, 'o': 64, 'u': 41}
EXPECTED_PER_OCC = {0: 161, 1: 369, 2: 209, 3: 83, 4: 66, 5: 24, 6: 16, 7: 25, 8: 4, 10: 1}
EXPECTED_PER_DISTINCT = {0: 26, 1: 42, 2: 47, 3: 22, 4: 24, 5: 7, 6: 7, 7: 3, 8: 2, 10: 1}
EXPECTED_FIRST = 'TORQUE_CAP_NM'
EXPECTED_LAST = 'applied'
EXPECTED_STREAM_SHA256 = "c2a2ef78d2393fe04204c4966c5e272beb6a09db8c789450ed4bf075d947ec06"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 958


def vowel_count(identifier):
    return sum(1 for c in identifier.lower() if c in VOWELS)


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


def vowel_chars(seq):
    counts = Counter()
    for ident in seq:
        for ch in ident.lower():
            if ch in VOWELS:
                counts[ch] += 1
    return {v: counts.get(v, 0) for v in VOWELS}


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"control identifier-vowel", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-vowel", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_control_identifier_vowel_total_distinct_and_no_vowel_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert sum(1 for x in ids if vowel_count(x) == 0) \
        == EXPECTED_NO_VOWEL_OCC
    assert sum(1 for x in set(ids) if vowel_count(x) == 0) \
        == EXPECTED_NO_VOWEL_DISTINCT
    assert sum(vowel_count(x) for x in ids) \
        == EXPECTED_TOTAL_VOWEL_CHARS_OCC


def test_control_identifier_vowel_chars_occurrence_exact():
    assert vowel_chars(identifier_stream()) == EXPECTED_VOWEL_CHARS_OCC
    assert sum(EXPECTED_VOWEL_CHARS_OCC.values()) \
        == EXPECTED_TOTAL_VOWEL_CHARS_OCC


def test_control_identifier_vowel_chars_distinct_exact():
    ids = identifier_stream()
    assert vowel_chars(set(ids)) == EXPECTED_VOWEL_CHARS_DISTINCT
    for key in EXPECTED_VOWEL_CHARS_OCC:
        assert EXPECTED_VOWEL_CHARS_DISTINCT[key] \
            <= EXPECTED_VOWEL_CHARS_OCC[key]


def test_control_identifier_vowel_per_identifier_occurrence_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(vowel_count(x) for x in ids).items())) \
        == EXPECTED_PER_OCC


def test_control_identifier_vowel_per_identifier_distinct_and_consistent():
    ids = identifier_stream()
    assert dict(sorted(
        Counter(vowel_count(x) for x in set(ids)).items())) \
        == EXPECTED_PER_DISTINCT
    assert sum(EXPECTED_PER_OCC.values()) == EXPECTED_TOTAL
    assert sum(EXPECTED_PER_DISTINCT.values()) == EXPECTED_DISTINCT
    assert EXPECTED_PER_OCC[0] == EXPECTED_NO_VOWEL_OCC
    assert EXPECTED_PER_DISTINCT[0] == EXPECTED_NO_VOWEL_DISTINCT
    assert sum(k * v for k, v in EXPECTED_PER_OCC.items()) \
        == EXPECTED_TOTAL_VOWEL_CHARS_OCC
    assert sum(k * v for k, v in EXPECTED_PER_DISTINCT.items()) \
        == sum(EXPECTED_VOWEL_CHARS_DISTINCT.values())


def test_control_identifier_vowel_probes():
    assert vowel_count("xyz") == 0
    assert vowel_count("aeiou") == 5
    assert vowel_count("AEIOU") == 5
    assert vowel_count("Delta") == 2
    assert vowel_count("_init_") == 2
    assert vowel_count("var1") == 1


def test_control_identifier_vowel_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_control_doc_identifier_vowel_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
