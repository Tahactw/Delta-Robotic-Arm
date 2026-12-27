"""#1668 seed_gate.py assert test-expression root names vs RUNBOOK.md (static).
AST/text only; target never imported/executed.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/seed_gate.py").read_text()
DOC = (ROOT / "gazebo-dynamic/RUNBOOK.md").read_text()
TREE = ast.parse(SRC)
ASSERTS = [n for n in ast.walk(TREE) if isinstance(n, ast.Assert)]
def root_name(node):
    while isinstance(node, (ast.Attribute, ast.Subscript, ast.Call)):
        node = node.value if isinstance(node,(ast.Attribute,ast.Subscript)) else node.func
    return node.id if isinstance(node, ast.Name) else None
ROOTS = [root_name(a.test) for a in ASSERTS]

DOC_ASSERTS = re.findall(r"^assert (.+)$", DOC, re.M)
def test_assert_root_names_empty():
    assert ASSERTS == [] and ROOTS == []
def test_no_assert_tokens_in_source():
    assert not re.search(r"\bassert\b", SRC)
    assert "AssertionError" not in SRC
def test_doc_assert_snippet_exact():
    assert DOC_ASSERTS == ["r['verified'] == r['sorted'] == r['cubes'], r",
                           "all(v['in_correct_box'] for v in r['final'].values())"]
    assert [re.match(r"([A-Za-z_]\w*)", s).group(1) for s in DOC_ASSERTS] == ["r", "all"]
def test_doc_only_divergence_pinned():
    # RUNBOOK bash heredoc asserts on run_result.json; seed_gate.py itself
    # has none and is never named in RUNBOOK.
    assert "seed_gate" not in DOC
    assert "results/run_result.json" in DOC
def test_cap_and_seed_anchors_kept():
    assert DOC.count("1.40") == 2
    assert DOC.count("6/6") == 3
