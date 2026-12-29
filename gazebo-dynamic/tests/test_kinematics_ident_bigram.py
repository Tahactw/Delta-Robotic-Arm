"""Static parity contract (#4124): scripts/kinematics.py identifier-bigram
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
SCRIPT = ROOT / "scripts" / "kinematics.py"

EXPECTED_TOTAL = 200
EXPECTED_DISTINCT = 57
EXPECTED_TOTAL_BIGRAMS_OCC = 353
EXPECTED_DISTINCT_BIGRAM_TYPES = 104
EXPECTED_MAX_BIGRAM_FREQ = 26
EXPECTED_NO_BIGRAM_OCC = 57
EXPECTED_NO_BIGRAM_DISTINCT = 14
EXPECTED_PER_OCC = {0: 57, 1: 71, 2: 22, 3: 14, 4: 17, 5: 6, 6: 4, 7: 3, 8: 1, 9: 5}
EXPECTED_PER_DISTINCT = {0: 14, 1: 13, 2: 7, 3: 6, 4: 6, 5: 3, 6: 4, 7: 2, 8: 1, 9: 1}
EXPECTED_FIRST = 'Rb'
EXPECTED_LAST = 'A'
EXPECTED_STREAM_SHA256 = "59e2c30b65cc60c746ee2d3ec7422f71d410052ed8899b0279fb9e86820153e2"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 200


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
        out += re.findall(r"kinematics identifier-bigram", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-bigram", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_kinematics_identifier_bigram_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_kinematics_identifier_bigram_totals_exact():
    bo = bigrams(identifier_stream())
    assert len(bo) == EXPECTED_TOTAL_BIGRAMS_OCC
    assert len(set(bo)) == EXPECTED_DISTINCT_BIGRAM_TYPES
    assert max(Counter(bo).values()) == EXPECTED_MAX_BIGRAM_FREQ


def test_kinematics_identifier_bigram_no_bigram_exact():
    ids = identifier_stream()
    assert sum(1 for x in ids if len(x) < 2) == EXPECTED_NO_BIGRAM_OCC
    assert sum(1 for x in set(ids) if len(x) < 2) \
        == EXPECTED_NO_BIGRAM_DISTINCT
    assert EXPECTED_PER_OCC.get(0, 0) == EXPECTED_NO_BIGRAM_OCC
    assert EXPECTED_PER_DISTINCT.get(0, 0) == EXPECTED_NO_BIGRAM_DISTINCT


def test_kinematics_identifier_bigram_per_identifier_exact():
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


def test_kinematics_identifier_bigram_probes():
    assert bigrams(["abc"]) == ["ab", "bc"]
    assert bigrams(["a"]) == []
    assert bigrams([""]) == []
    assert bigrams(["ab", "cd"]) == ["ab", "cd"]
    assert bigrams(["aaa"]) == ["aa", "aa"]


def test_kinematics_identifier_bigram_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_kinematics_doc_identifier_bigram_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
