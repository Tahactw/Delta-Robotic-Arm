"""Static parity contract (#4154): scripts/closure_report.py identifier-trigram
distribution/roots vs documented identifier-trigram anchors.

Pins exact Python 3.12 ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name and
ast.Attribute.attr, every occurrence, in pre-order; identifier-trigram =
each adjacent 3-character substring of an identifier, identifiers shorter
than 2 chars contribute none): total/distinct identifiers, total trigrams
(occurrences), distinct trigram types, maximum trigram frequency,
identifiers with no trigram (occurrences/distinct), the full
trigrams-per-identifier distribution (occurrences and distinct), first/last
identifiers, a SHA-256 digest of the full ordered identifier stream, and
documented ``identifier-trigram`` anchors in Markdown under
gazebo-dynamic/ (exact empty set; no ``identifier-trigram`` occurrence).
Stdlib only; target script is parsed as text, never imported/executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "closure_report.py"

EXPECTED_TOTAL = 333
EXPECTED_DISTINCT = 93
EXPECTED_TOTAL_TRIGRAMS_OCC = 1135
EXPECTED_DISTINCT_TRIGRAM_TYPES = 262
EXPECTED_MAX_TRIGRAM_FREQ = 36
EXPECTED_NO_TRIGRAM_OCC = 18
EXPECTED_NO_TRIGRAM_DISTINCT = 4
EXPECTED_PER_OCC = {0: 18, 1: 47, 2: 73, 3: 59, 4: 60, 5: 28, 6: 8, 7: 7, 8: 22, 9: 2, 10: 6, 11: 2, 12: 1}
EXPECTED_PER_DISTINCT = {0: 4, 1: 15, 2: 19, 3: 12, 4: 14, 5: 10, 6: 4, 7: 3, 8: 7, 9: 1, 10: 2, 11: 1, 12: 1}
EXPECTED_FIRST = 'COLUMN'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = "35d57ff93bbb17ac5d1a3c5fb32299a1c516ee2c36b851502e625cd9fc9f8bdd"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 333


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


def trigrams(seq):
    return [x[i:i + 3] for x in seq for i in range(len(x) - 2)]


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"closure_report identifier-trigram", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-trigram", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_trigram_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_trigram_totals_exact():
    bo = trigrams(identifier_stream())
    assert len(bo) == EXPECTED_TOTAL_TRIGRAMS_OCC
    assert len(set(bo)) == EXPECTED_DISTINCT_TRIGRAM_TYPES
    assert max(Counter(bo).values()) == EXPECTED_MAX_TRIGRAM_FREQ


def test_closure_report_identifier_trigram_no_trigram_exact():
    ids = identifier_stream()
    assert sum(1 for x in ids if len(x) < 3) == EXPECTED_NO_TRIGRAM_OCC
    assert sum(1 for x in set(ids) if len(x) < 3) \
        == EXPECTED_NO_TRIGRAM_DISTINCT
    assert EXPECTED_PER_OCC.get(0, 0) == EXPECTED_NO_TRIGRAM_OCC
    assert EXPECTED_PER_DISTINCT.get(0, 0) == EXPECTED_NO_TRIGRAM_DISTINCT


def test_closure_report_identifier_trigram_per_identifier_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(
        max(len(x) - 2, 0) for x in ids).items())) == EXPECTED_PER_OCC
    assert dict(sorted(Counter(
        max(len(x) - 2, 0) for x in set(ids)).items())) \
        == EXPECTED_PER_DISTINCT
    assert sum(EXPECTED_PER_OCC.values()) == EXPECTED_TOTAL
    assert sum(EXPECTED_PER_DISTINCT.values()) == EXPECTED_DISTINCT
    assert sum(k * v for k, v in EXPECTED_PER_OCC.items()) \
        == EXPECTED_TOTAL_TRIGRAMS_OCC


def test_closure_report_identifier_trigram_probes():
    assert trigrams(["abcd"]) == ["abc", "bcd"]
    assert trigrams(["abc"]) == ["abc"]
    assert trigrams(["ab"]) == []
    assert trigrams([""]) == []
    assert trigrams(["abc", "def"]) == ["abc", "def"]
    assert trigrams(["aaaa"]) == ["aaa", "aaa"]


def test_closure_report_identifier_trigram_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_closure_report_doc_identifier_trigram_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
