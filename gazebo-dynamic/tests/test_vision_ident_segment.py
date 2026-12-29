"""Static parity contract (#4095): scripts/vision.py identifier-segment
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
SCRIPT = ROOT / "scripts" / "vision.py"

EXPECTED_TOTAL = 1257
EXPECTED_DISTINCT = 246
EXPECTED_TOTAL_SEGMENTS_OCC = 1542
EXPECTED_EMPTY_SEGMENTS_OCC = 26
EXPECTED_NONEMPTY_SEGMENTS_OCC = 1516
EXPECTED_MAX_SEGMENTS = 5
EXPECTED_SEG_PER_OCC = {1: 1035, 2: 165, 3: 53, 4: 2, 5: 2}
EXPECTED_SEG_PER_DISTINCT = {1: 173, 2: 50, 3: 21, 4: 1, 5: 1}
EXPECTED_SEG_LEN_OCC = {0: 26, 1: 240, 2: 283, 3: 278, 4: 270, 5: 187, 6: 141, 7: 68, 8: 25, 9: 10, 10: 6, 11: 3, 12: 5}
EXPECTED_SEG_LEN_DISTINCT = {0: 11, 1: 36, 2: 45, 3: 56, 4: 56, 5: 49, 6: 42, 7: 23, 8: 12, 9: 3, 10: 5, 11: 2, 12: 5}
EXPECTED_TOTAL_SEGMENTS_DISTINCT = 345
EXPECTED_EMPTY_SEGMENTS_DISTINCT = 11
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


def segments(seq):
    return [s for ident in seq for s in ident.split("_")]


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"vision identifier-segment", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-segment", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_vision_identifier_segment_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT
    assert max(len(x.split("_")) for x in ids) == EXPECTED_MAX_SEGMENTS


def test_vision_identifier_segment_totals_occurrence_exact():
    segs = segments(identifier_stream())
    assert len(segs) == EXPECTED_TOTAL_SEGMENTS_OCC
    assert segs.count("") == EXPECTED_EMPTY_SEGMENTS_OCC
    assert len(segs) - segs.count("") == EXPECTED_NONEMPTY_SEGMENTS_OCC
    assert EXPECTED_EMPTY_SEGMENTS_OCC + EXPECTED_NONEMPTY_SEGMENTS_OCC \
        == EXPECTED_TOTAL_SEGMENTS_OCC


def test_vision_identifier_segment_per_identifier_exact():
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


def test_vision_identifier_segment_lengths_exact():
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


def test_vision_identifier_segment_distinct_totals_exact():
    segs = segments(set(identifier_stream()))
    assert len(segs) == EXPECTED_TOTAL_SEGMENTS_DISTINCT
    assert segs.count("") == EXPECTED_EMPTY_SEGMENTS_DISTINCT


def test_vision_identifier_segment_probes():
    assert segments(["abc"]) == ["abc"]
    assert segments(["a_b"]) == ["a", "b"]
    assert segments(["_init_"]) == ["", "init", ""]
    assert segments(["a__b"]) == ["a", "", "b"]
    assert segments(["TORQUE_CAP_NM"]) == ["TORQUE", "CAP", "NM"]


def test_vision_identifier_segment_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_vision_doc_identifier_segment_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
