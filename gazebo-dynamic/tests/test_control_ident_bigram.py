"""Static parity contract (#4123): scripts/control.py identifier-bigram
distribution/roots vs documented identifier-bigram anchors.

Pins exact Python 3.12 ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name and
ast.Attribute.attr, every occurrence, in pre-order; identifier-bigram =
each adjacent 2-character substring of an identifier, identifiers shorter
than 2 chars contribute none): total/distinct identifiers, total bigrams
(occurrences), distinct bigram types, maximum bigram frequency,
identifiers with no bigram (occurrences/distinct), the full
bigrams-per-identifier distribution (occurrences and distinct), first/last
identifiers, a SHA-256 digest of the full ordered identifier stream, and
documented ``identifier-bigram`` anchors in Markdown under
gazebo-dynamic/ (exact empty set; no ``identifier-bigram`` occurrence).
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
EXPECTED_TOTAL_BIGRAMS_OCC = 4135
EXPECTED_DISTINCT_BIGRAM_TYPES = 294
EXPECTED_MAX_BIGRAM_FREQ = 191
EXPECTED_NO_BIGRAM_OCC = 106
EXPECTED_NO_BIGRAM_DISTINCT = 15
EXPECTED_PER_OCC = {0: 106, 1: 80, 2: 92, 3: 253, 4: 104, 5: 58, 6: 58, 7: 61, 8: 26, 9: 34, 10: 12, 11: 12, 12: 16, 13: 10, 14: 21, 15: 5, 16: 7, 18: 2, 26: 1}
EXPECTED_PER_DISTINCT = {0: 15, 1: 15, 2: 23, 3: 15, 4: 19, 5: 15, 6: 15, 7: 14, 8: 9, 9: 9, 10: 6, 11: 4, 12: 8, 13: 4, 14: 1, 15: 3, 16: 3, 18: 2, 26: 1}
EXPECTED_FIRST = 'TORQUE_CAP_NM'
EXPECTED_LAST = 'applied'
EXPECTED_STREAM_SHA256 = "c2a2ef78d2393fe04204c4966c5e272beb6a09db8c789450ed4bf075d947ec06"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 958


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


def bigrams(seq):
    return [x[i:i + 2] for x in seq for i in range(len(x) - 1)]


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"control identifier-bigram", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-bigram", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_control_identifier_bigram_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_control_identifier_bigram_totals_exact():
    bo = bigrams(identifier_stream())
    assert len(bo) == EXPECTED_TOTAL_BIGRAMS_OCC
    assert len(set(bo)) == EXPECTED_DISTINCT_BIGRAM_TYPES
    assert max(Counter(bo).values()) == EXPECTED_MAX_BIGRAM_FREQ


def test_control_identifier_bigram_no_bigram_exact():
    ids = identifier_stream()
    assert sum(1 for x in ids if len(x) < 2) == EXPECTED_NO_BIGRAM_OCC
    assert sum(1 for x in set(ids) if len(x) < 2) \
        == EXPECTED_NO_BIGRAM_DISTINCT
    assert EXPECTED_PER_OCC.get(0, 0) == EXPECTED_NO_BIGRAM_OCC
    assert EXPECTED_PER_DISTINCT.get(0, 0) == EXPECTED_NO_BIGRAM_DISTINCT


def test_control_identifier_bigram_per_identifier_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(
        max(len(x) - 1, 0) for x in ids).items())) == EXPECTED_PER_OCC
    assert dict(sorted(Counter(
        max(len(x) - 1, 0) for x in set(ids)).items())) \
        == EXPECTED_PER_DISTINCT
    assert sum(EXPECTED_PER_OCC.values()) == EXPECTED_TOTAL
    assert sum(EXPECTED_PER_DISTINCT.values()) == EXPECTED_DISTINCT
    assert sum(k * v for k, v in EXPECTED_PER_OCC.items()) \
        == EXPECTED_TOTAL_BIGRAMS_OCC


def test_control_identifier_bigram_probes():
    assert bigrams(["abc"]) == ["ab", "bc"]
    assert bigrams(["a"]) == []
    assert bigrams([""]) == []
    assert bigrams(["ab", "cd"]) == ["ab", "cd"]
    assert bigrams(["aaa"]) == ["aa", "aa"]


def test_control_identifier_bigram_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_control_doc_identifier_bigram_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
