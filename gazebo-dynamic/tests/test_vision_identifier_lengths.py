"""Static parity contract (#3795): scripts/vision.py identifier-length
distribution/roots vs documented identifier-length anchors.

Pins exact Python 3.12 ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name and
ast.Attribute.attr, every occurrence, in pre-order): total, distinct,
sum of lengths, max length, median length, length buckets, longest
identifiers, first/last identifiers, a SHA-256 digest of the full ordered
identifier stream, and documented ``identifier-length`` anchors in
Markdown under gazebo-dynamic/ (exact empty set; no ``identifier-length``
occurrence at all).
Stdlib only; target script is parsed as text, never imported/executed.
"""
import ast
import hashlib
import re
import statistics
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"

EXPECTED_TOTAL = 1257
EXPECTED_DISTINCT = 246
EXPECTED_SUM_LEN = 5705
EXPECTED_MAX_LEN = 20
EXPECTED_MEDIAN_LEN = 4.0
EXPECTED_BUCKETS = {1: 175, 2: 250, 3: 174, 4: 181, 5: 106, 6: 108, 7: 72, 8: 20, 9: 37, 10: 54, 11: 14, 12: 26, 13: 13, 14: 14, 16: 1, 17: 1, 18: 5, 19: 5, 20: 1}
EXPECTED_LONGEST = ['apply_camera_realism']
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


def lengths():
    return [len(x) for x in identifier_stream()]


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"vision identifier-length", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-length", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_vision_identifier_length_total_and_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_vision_identifier_length_sum_max_median_exact():
    lens = lengths()
    assert sum(lens) == EXPECTED_SUM_LEN
    assert max(lens) == EXPECTED_MAX_LEN
    assert float(statistics.median(lens)) == EXPECTED_MEDIAN_LEN


def test_vision_identifier_length_buckets_exact():
    assert dict(sorted(Counter(lengths()).items())) == EXPECTED_BUCKETS


def test_vision_identifier_length_buckets_consistent():
    assert sum(EXPECTED_BUCKETS.values()) == EXPECTED_TOTAL
    assert sum(k * v for k, v in EXPECTED_BUCKETS.items()) == EXPECTED_SUM_LEN
    assert max(EXPECTED_BUCKETS) == EXPECTED_MAX_LEN


def test_vision_identifier_length_longest_exact():
    ids = identifier_stream()
    assert sorted({x for x in ids if len(x) == EXPECTED_MAX_LEN}) == EXPECTED_LONGEST


def test_vision_identifier_length_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() == EXPECTED_STREAM_SHA256


def test_vision_doc_identifier_length_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
