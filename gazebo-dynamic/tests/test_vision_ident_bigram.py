"""Static parity contract (#4125): scripts/vision.py identifier-bigram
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
SCRIPT = ROOT / "scripts" / "vision.py"

EXPECTED_TOTAL = 1257
EXPECTED_DISTINCT = 246
EXPECTED_TOTAL_BIGRAMS_OCC = 4448
EXPECTED_DISTINCT_BIGRAM_TYPES = 411
EXPECTED_MAX_BIGRAM_FREQ = 110
EXPECTED_NO_BIGRAM_OCC = 175
EXPECTED_NO_BIGRAM_DISTINCT = 18
EXPECTED_PER_OCC = {0: 175, 1: 250, 2: 174, 3: 181, 4: 106, 5: 108, 6: 72, 7: 20, 8: 37, 9: 54, 10: 14, 11: 26, 12: 13, 13: 14, 15: 1, 16: 1, 17: 5, 18: 5, 19: 1}
EXPECTED_PER_DISTINCT = {0: 18, 1: 33, 2: 26, 3: 25, 4: 23, 5: 26, 6: 20, 7: 8, 8: 9, 9: 22, 10: 6, 11: 11, 12: 6, 13: 5, 15: 1, 16: 1, 17: 2, 18: 3, 19: 1}
EXPECTED_FIRST = 'CAM_POS'
EXPECTED_LAST = 'out'
EXPECTED_STREAM_SHA256 = "dcfcebc8793be43fcb11a057f8645d4c982b38becb53f52b897fc7461a7fa067"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 1257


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
        out += re.findall(r"vision identifier-bigram", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-bigram", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_vision_identifier_bigram_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_vision_identifier_bigram_totals_exact():
    bo = bigrams(identifier_stream())
    assert len(bo) == EXPECTED_TOTAL_BIGRAMS_OCC
    assert len(set(bo)) == EXPECTED_DISTINCT_BIGRAM_TYPES
    assert max(Counter(bo).values()) == EXPECTED_MAX_BIGRAM_FREQ


def test_vision_identifier_bigram_no_bigram_exact():
    ids = identifier_stream()
    assert sum(1 for x in ids if len(x) < 2) == EXPECTED_NO_BIGRAM_OCC
    assert sum(1 for x in set(ids) if len(x) < 2) \
        == EXPECTED_NO_BIGRAM_DISTINCT
    assert EXPECTED_PER_OCC.get(0, 0) == EXPECTED_NO_BIGRAM_OCC
    assert EXPECTED_PER_DISTINCT.get(0, 0) == EXPECTED_NO_BIGRAM_DISTINCT


def test_vision_identifier_bigram_per_identifier_exact():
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


def test_vision_identifier_bigram_probes():
    assert bigrams(["abc"]) == ["ab", "bc"]
    assert bigrams(["a"]) == []
    assert bigrams([""]) == []
    assert bigrams(["ab", "cd"]) == ["ab", "cd"]
    assert bigrams(["aaa"]) == ["aa", "aa"]


def test_vision_identifier_bigram_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_vision_doc_identifier_bigram_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
