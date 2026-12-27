"""#1669 pid_compare.py assert test-expression root names vs PID.md (static).
AST/text only; target never imported/executed. Bench analytic; PD seed 42 not claimed.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/pid_compare.py").read_text()
DOC = (ROOT / "gazebo-dynamic/PID.md").read_text()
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
    assert DOC.count("pid_compare") == 7
    assert ROOTS == []
def test_pid_anchors_kept():
    assert "kp=8, kd=0.55, ki=1.2" in DOC
    assert DOC.count("1.40") == 5 and "±0.03" in DOC
    assert "PD seed 42 | interrupted by VM restart, not claimed" in DOC
