"""Static parity contract (#3584): scripts/kinematics.py ast-branch
count/roots vs documented ast-branch anchors.

Pins exact Python 3.12 ast.parse stats (branch count per node =
len(list(ast.iter_child_nodes(node)))): total/internal/leaf nodes, max
children, distinct child counts, full child-count histogram, max-child
node types, first/last (type, child-count) pairs in DFS pre-order, a
SHA-256 digest of the full ordered branch stream, and documented
``ast-branch`` anchors in Markdown under gazebo-dynamic/ (exact empty
set; no ``ast-branch`` occurrence at all). Stdlib only; target script
is parsed as text, never imported/executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "kinematics.py"

EXPECTED_TOTAL = 719
EXPECTED_INTERNAL = 385
EXPECTED_LEAF = 334
EXPECTED_MAX_CHILDREN = 26
EXPECTED_DISTINCT_CHILD_COUNTS = 9
EXPECTED_HISTOGRAM = {0: 334, 1: 188, 2: 114, 3: 65, 4: 10, 5: 5, 6: 1, 10: 1, 26: 1}
EXPECTED_MAX_CHILD_TYPES = {'For': 1}
EXPECTED_FIRST = ('Module', 6)
EXPECTED_LAST = ('Constant', 0)
EXPECTED_STREAM_SHA256 = "b1a5628a21224fadd8f91e840c65bf377cd177c813a6ee1543206e56746245e8"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 719


def branch_stream():
    tree = ast.parse(SCRIPT.read_text())
    stream = []

    def walk(node):
        stream.append((type(node).__name__,
                       len(list(ast.iter_child_nodes(node)))))
        for child in ast.iter_child_nodes(node):
            walk(child)

    walk(tree)
    return stream


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"kinematics ast-branch", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"ast-branch", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_kinematics_ast_branch_totals_exact():
    stream = branch_stream()
    assert len(stream) == EXPECTED_TOTAL
    assert sum(1 for _, c in stream if c > 0) == EXPECTED_INTERNAL
    assert sum(1 for _, c in stream if c == 0) == EXPECTED_LEAF
    assert EXPECTED_INTERNAL + EXPECTED_LEAF == EXPECTED_TOTAL


def test_kinematics_ast_branch_max_and_distinct_exact():
    stream = branch_stream()
    assert max(c for _, c in stream) == EXPECTED_MAX_CHILDREN
    assert len({c for _, c in stream}) == EXPECTED_DISTINCT_CHILD_COUNTS


def test_kinematics_ast_branch_histogram_exact():
    stream = branch_stream()
    hist = dict(sorted(Counter(c for _, c in stream).items()))
    assert hist == EXPECTED_HISTOGRAM


def test_kinematics_ast_branch_histogram_sums_exact():
    assert sum(EXPECTED_HISTOGRAM.values()) == EXPECTED_TOTAL
    # Every node except the root is exactly one node's child.
    assert sum(k * v for k, v in EXPECTED_HISTOGRAM.items()) == EXPECTED_TOTAL - 1
    assert EXPECTED_HISTOGRAM[0] == EXPECTED_LEAF
    assert max(EXPECTED_HISTOGRAM) == EXPECTED_MAX_CHILDREN
    assert len(EXPECTED_HISTOGRAM) == EXPECTED_DISTINCT_CHILD_COUNTS


def test_kinematics_ast_branch_max_child_types_exact():
    stream = branch_stream()
    mx = max(c for _, c in stream)
    assert dict(Counter(t for t, c in stream if c == mx)) == EXPECTED_MAX_CHILD_TYPES
    assert sum(EXPECTED_MAX_CHILD_TYPES.values()) == EXPECTED_HISTOGRAM[EXPECTED_MAX_CHILDREN]


def test_kinematics_ast_branch_first_and_last_exact():
    stream = branch_stream()
    assert stream[0] == EXPECTED_FIRST
    assert stream[0][0] == "Module"
    assert stream[-1] == EXPECTED_LAST


def test_kinematics_ast_branch_stream_digest_exact():
    stream = branch_stream()
    assert hashlib.sha256(repr(stream).encode()).hexdigest() == EXPECTED_STREAM_SHA256


def test_kinematics_doc_ast_branch_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(branch_stream()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
