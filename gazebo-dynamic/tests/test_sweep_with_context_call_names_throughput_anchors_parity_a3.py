"""#1637 sweep.py with-statement context call names vs THROUGHPUT.md (static).

AST/text only; target code is never imported or executed. Measured anchors
below are Dash's gate record, not re-measured here.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/sweep.py").read_text()
DOC = (ROOT / "gazebo-dynamic/THROUGHPUT.md").read_text()
TREE = ast.parse(SRC)

WITHS = sorted(
    (n.lineno, ast.unparse(it.context_expr.func),
     ast.unparse(it.optional_vars) if it.optional_vars else None)
    for n in ast.walk(TREE) if isinstance(n, ast.With) for it in n.items)

def test_with_context_calls_exact():
    assert [w[1] for w in WITHS] == ["open", "open", "open"]
    assert [w[2] for w in WITHS] == ["fh", "fh", "fh"]
    assert sum(isinstance(n, ast.AsyncWith) for n in ast.walk(TREE)) == 0

def test_with_context_shapes():
    assert 'with open(path, "w", newline="") as fh:' in SRC
    assert '"scenario_manifest.json"), "w") as fh:' in SRC
    assert '"run_result.json")) as fh:' in SRC
    assert SRC.count("with open(") == 3

def test_doc_has_no_with_anchors():
    assert "with open" not in DOC and "open(" not in DOC
    assert "__enter__" not in DOC and "__exit__" not in DOC
    assert "context manager" not in DOC.lower()
    assert len(re.findall(r"\bwith\b", DOC, re.I)) == 8  # prose only

def test_code_only_divergence_pinned():
    # All three context managers are builtin open(); the doc documents
    # sweep behaviour/anchors but never a with-statement or file handle.
    assert "fh" not in DOC.split()
    assert DOC.count("sweep.py") >= 1

def test_measured_anchors_kept_not_remeasured():
    assert DOC.count("12/12") == 2 and DOC.count("10.36") == 2
    assert DOC.count("0.79%") == 2 and DOC.count("13.0") == 1
