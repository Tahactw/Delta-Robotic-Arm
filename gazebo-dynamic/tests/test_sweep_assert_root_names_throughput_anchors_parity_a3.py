"""#1667 sweep.py assert test-expression root names vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Measured anchors are Dash gate record, not re-measured.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/sweep.py").read_text()
DOC = (ROOT / "gazebo-dynamic/THROUGHPUT.md").read_text()
TREE = ast.parse(SRC)
ASSERTS = [n for n in ast.walk(TREE) if isinstance(n, ast.Assert)]
def root_name(node):
    while isinstance(node, (ast.Attribute, ast.Subscript, ast.Call)):
        node = node.value if isinstance(node,(ast.Attribute,ast.Subscript)) else node.func
    return node.id if isinstance(node, ast.Name) else None
ROOTS = [root_name(a.test) for a in ASSERTS]

def test_assert_root_names_empty():
    assert ASSERTS == [] and ROOTS == []
def test_no_assert_tokens_in_source():
    assert not re.search(r"\bassert\b", SRC)
    assert "AssertionError" not in SRC
def test_doc_has_no_assert_anchors():
    assert not re.search(r"(?i)\bassert\w*", DOC)
    assert "AssertionError" not in DOC
def test_empty_empty_parity_pinned():
    # Neither script nor doc uses asserts; sweep.py is named in doc.
    assert DOC.count("sweep.py") == 4
    assert ROOTS == []
def test_measured_anchors_kept_not_remeasured():
    assert DOC.count("12/12") == 2 and DOC.count("10.36") == 2
    assert DOC.count("0.79%") == 2 and DOC.count("13.0") == 1
