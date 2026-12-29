"""Static parity contract (#4093): scripts/control.py identifier-segment
distribution/roots vs documented identifier-segment anchors.

Pins exact Python 3.12 ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name and
ast.Attribute.attr, every occurrence, in pre-order; segment = part of an
identifier split on "_", empty parts count as empty segments): total,
distinct, total/empty/nonempty segment occurrences, max segments,
segments-per-identifier distributions (occurrence and distinct),
segment-length distributions (occurrence and distinct-identifier),
total/empty distinct segments, first/last identifiers, a SHA-256 digest
of the full ordered identifier stream, and documented
``identifier-segment`` anchors in Markdown under gazebo-dynamic/
(exact empty set; no ``identifier-segment`` occurrence).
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
EXPECTED_TOTAL_SEGMENTS_OCC = 1203
EXPECTED_EMPTY_SEGMENTS_OCC = 103
EXPECTED_NONEMPTY_SEGMENTS_OCC = 1100
EXPECTED_MAX_SEGMENTS = 5
EXPECTED_SEG_PER_OCC = {1: 771, 2: 143, 3: 36, 4: 2, 5: 6}
EXPECTED_SEG_PER_DISTINCT = {1: 130, 2: 42, 3: 7, 4: 1, 5: 1}
EXPECTED_SEG_LEN_OCC = {0: 103, 1: 136, 2: 82, 3: 140, 4: 326, 5: 136, 6: 101, 7: 72, 8: 45, 9: 18, 10: 16, 11: 8, 12: 13, 13: 3, 16: 1, 17: 2, 19: 1}
EXPECTED_SEG_LEN_DISTINCT = {0: 19, 1: 23, 2: 15, 3: 38, 4: 37, 5: 33, 6: 20, 7: 19, 8: 15, 9: 7, 10: 4, 11: 5, 12: 4, 13: 2, 16: 1, 17: 1, 19: 1}
EXPECTED_TOTAL_SEGMENTS_DISTINCT = 244
EXPECTED_EMPTY_SEGMENTS_DISTINCT = 19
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


def segments(seq):
    return [s for ident in seq for s in ident.split("_")]


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"control identifier-segment", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-segment", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_control_identifier_segment_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert max(len(x.split("_")) for x in ids) == EXPECTED_MAX_SEGMENTS


def test_control_identifier_segment_totals_occurrence_exact():
    segs = segments(identifier_stream())
    assert len(segs) == EXPECTED_TOTAL_SEGMENTS_OCC
    assert segs.count("") == EXPECTED_EMPTY_SEGMENTS_OCC
    assert len(segs) - segs.count("") == EXPECTED_NONEMPTY_SEGMENTS_OCC
    assert EXPECTED_EMPTY_SEGMENTS_OCC + EXPECTED_NONEMPTY_SEGMENTS_OCC \
        == EXPECTED_TOTAL_SEGMENTS_OCC


def test_control_identifier_segment_per_identifier_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(
        len(x.split("_")) for x in ids).items())) == EXPECTED_SEG_PER_OCC
    assert dict(sorted(Counter(
        len(x.split("_")) for x in set(ids)).items())) \
        == EXPECTED_SEG_PER_DISTINCT
    assert sum(EXPECTED_SEG_PER_OCC.values()) == EXPECTED_TOTAL
    assert sum(EXPECTED_SEG_PER_DISTINCT.values()) == EXPECTED_DISTINCT
    assert sum(k * v for k, v in EXPECTED_SEG_PER_OCC.items()) \
        == EXPECTED_TOTAL_SEGMENTS_OCC
    assert sum(k * v for k, v in EXPECTED_SEG_PER_DISTINCT.items()) \
        == EXPECTED_TOTAL_SEGMENTS_DISTINCT


def test_control_identifier_segment_lengths_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(
        len(s) for s in segments(ids)).items())) == EXPECTED_SEG_LEN_OCC
    assert dict(sorted(Counter(
        len(s) for s in segments(set(ids))).items())) \
        == EXPECTED_SEG_LEN_DISTINCT
    assert sum(EXPECTED_SEG_LEN_OCC.values()) \
        == EXPECTED_TOTAL_SEGMENTS_OCC
    assert sum(EXPECTED_SEG_LEN_DISTINCT.values()) \
        == EXPECTED_TOTAL_SEGMENTS_DISTINCT
    assert EXPECTED_SEG_LEN_OCC[0] == EXPECTED_EMPTY_SEGMENTS_OCC
    assert EXPECTED_SEG_LEN_DISTINCT[0] == EXPECTED_EMPTY_SEGMENTS_DISTINCT


def test_control_identifier_segment_distinct_totals_exact():
    segs = segments(set(identifier_stream()))
    assert len(segs) == EXPECTED_TOTAL_SEGMENTS_DISTINCT
    assert segs.count("") == EXPECTED_EMPTY_SEGMENTS_DISTINCT


def test_control_identifier_segment_probes():
    assert segments(["abc"]) == ["abc"]
    assert segments(["a_b"]) == ["a", "b"]
    assert segments(["_init_"]) == ["", "init", ""]
    assert segments(["a__b"]) == ["a", "", "b"]
    assert segments(["TORQUE_CAP_NM"]) == ["TORQUE", "CAP", "NM"]


def test_control_identifier_segment_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_control_doc_identifier_segment_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
