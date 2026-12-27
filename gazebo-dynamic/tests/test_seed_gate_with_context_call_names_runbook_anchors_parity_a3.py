"""#1638 seed_gate.py with-statement context call names vs RUNBOOK.md (static).

AST/text only; target code is never imported or executed.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/seed_gate.py").read_text()
DOC = (ROOT / "gazebo-dynamic/RUNBOOK.md").read_text()
TREE = ast.parse(SRC)

WITHS = sorted(
    (n.lineno, ast.unparse(it.context_expr.func),
     ast.unparse(it.optional_vars) if it.optional_vars else None)
    for n in ast.walk(TREE) if isinstance(n, ast.With) for it in n.items)

def test_with_context_calls_exact():
    assert [w[1] for w in WITHS] == [
        "path.open", "tempfile.TemporaryDirectory",
        "tempfile.TemporaryDirectory"]
    assert [w[2] for w in WITHS] == ["handle", "tmp", "tmp"]
    assert sum(isinstance(n, ast.AsyncWith) for n in ast.walk(TREE)) == 0

def test_with_context_shapes():
    assert 'with path.open(newline="", encoding="utf-8", errors="strict") as handle:' in SRC
    assert SRC.count("with tempfile.TemporaryDirectory() as tmp:") == 2

def test_doc_has_no_with_anchors():
    assert "seed_gate" not in DOC
    assert "TemporaryDirectory" not in DOC and "path.open" not in DOC
    assert "__enter__" not in DOC and "__exit__" not in DOC
    assert len(re.findall(r"\bwith\b", DOC, re.I)) == 0

def test_code_only_divergence_pinned():
    # Dotted context calls exist only in code; RUNBOOK never names the
    # script, its handles, or any context manager.
    assert "handle" not in DOC and "tempfile" not in DOC
    assert "context manager" not in DOC.lower()

def test_gate_anchors_kept():
    assert DOC.count("1.40") == 2 and DOC.count("6/6") == 3
