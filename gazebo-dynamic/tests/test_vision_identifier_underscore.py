"""Static parity contract (#3855): scripts/vision.py identifier-underscore
distribution/roots vs documented identifier-underscore anchors.

Pins exact Python 3.12 ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name and
ast.Attribute.attr, every occurrence, in pre-order): total, distinct,
underscore-count buckets (0, 1, 2, 3+), first sorted distinct examples per
bucket, leading/trailing/contains-``__`` occurrence counts, max underscore
count, first/last identifiers, a SHA-256 digest of the full ordered
identifier stream, and documented ``identifier-underscore`` anchors in
Markdown under gazebo-dynamic/ (exact empty set; no
``identifier-underscore`` occurrence at all).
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
EXPECTED_BUCKETS = {'0': 1035, '1': 165, '2': 53, '3+': 4}
EXPECTED_EXAMPLES = {'0': ['FX', 'FY', 'GaussianBlur'], '1': ['CAM_POS', 'COLOR_BGR2HSV', 'HSV_RANGES'], '2': ['CHAIN_APPROX_SIMPLE', 'CUBE_SIZE_M', 'CUBE_TOP_Z'], '3+': ['__init__', '_circular_hue_stats']}
EXPECTED_LEADING = 16
EXPECTED_TRAILING = 6
EXPECTED_CONTAINS_DOUBLE = 2
EXPECTED_MAX_UNDERSCORES = 4
EXPECTED_FIRST = 'CAM_POS'
EXPECTED_LAST = 'out'
EXPECTED_STREAM_SHA256 = "dcfcebc8793be43fcb11a057f8645d4c982b38becb53f52b897fc7461a7fa067"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 1257


def bucket(identifier):
    count = identifier.count("_")
    return str(count) if count < 3 else "3+"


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


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"vision identifier-underscore", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-underscore", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_vision_identifier_underscore_total_and_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_vision_identifier_underscore_buckets_exact():
    ids = identifier_stream()
    counts = Counter(bucket(x) for x in ids)
    assert {b: counts[b] for b in ("0", "1", "2", "3+") if counts[b]} \
        == EXPECTED_BUCKETS


def test_vision_identifier_underscore_examples_exact():
    ids = identifier_stream()
    examples = {b: sorted({x for x in ids if bucket(x) == b})[:3]
                 for b in EXPECTED_BUCKETS}
    assert examples == EXPECTED_EXAMPLES


def test_vision_identifier_underscore_buckets_consistent():
    assert sum(EXPECTED_BUCKETS.values()) == EXPECTED_TOTAL
    assert set(EXPECTED_EXAMPLES) == set(EXPECTED_BUCKETS)
    for name, examples in EXPECTED_EXAMPLES.items():
        assert examples == sorted(examples)
        assert all(bucket(x) == name for x in examples)


def test_vision_identifier_underscore_bucket_probes():
    assert bucket("plain") == "0"
    assert bucket("one_under") == "1"
    assert bucket("_leading") == "1"
    assert bucket("two_under_score") == "2"
    assert bucket("__init__") == "3+"
    assert bucket("a_b_c_d") == "3+"


def test_vision_identifier_underscore_leading_trailing_double_max():
    ids = identifier_stream()
    assert sum(1 for x in ids if x.startswith("_")) == EXPECTED_LEADING
    assert sum(1 for x in ids if x.endswith("_")) == EXPECTED_TRAILING
    assert sum(1 for x in ids if "__" in x) == EXPECTED_CONTAINS_DOUBLE
    assert max(x.count("_") for x in ids) == EXPECTED_MAX_UNDERSCORES


def test_vision_identifier_underscore_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_vision_doc_identifier_underscore_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
