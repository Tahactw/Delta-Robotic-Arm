"""#1639 pid_compare.py with-statement context call names vs PID.md (static).

AST/text only; target code is never imported or executed. Bench is analytic;
PD seed 42 is not claimed.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/pid_compare.py").read_text()
DOC = (ROOT / "gazebo-dynamic/PID.md").read_text()
TREE = ast.parse(SRC)

WITHS = sorted(
    (n.lineno, ast.unparse(it.context_expr.func),
     ast.unparse(it.optional_vars) if it.optional_vars else None)
    for n in ast.walk(TREE) if isinstance(n, ast.With) for it in n.items)

def test_with_context_calls_exact():
    assert [w[1] for w in WITHS] == ["open", "open", "open"]
    assert [w[2] for w in WITHS] == ["f", "f", "f"]
    assert sum(isinstance(n, ast.AsyncWith) for n in ast.walk(TREE)) == 0

def test_with_context_shapes():
    assert "with open(path) as f:" in SRC
    assert 'with open(os.path.join(args.out_dir, "pid_compare.json"), "w") as f:' in SRC
    assert 'with open(os.path.join(args.out_dir, "pid_compare.csv"), "w",' in SRC
    assert SRC.count("with open(") == 3

def test_doc_has_no_with_anchors():
    assert "with open" not in DOC and "open(" not in DOC
    assert "__enter__" not in DOC and "__exit__" not in DOC
    assert "context manager" not in DOC.lower()
    assert len(re.findall(r"\bwith\b", DOC, re.I)) == 4  # prose only

def test_code_only_divergence_pinned():
    # Builtin open() context managers are code-only; PID.md names the
    # pid_compare outputs but never a with-statement or file handle.
    assert "pid_compare.json" in DOC and "pid_compare.csv" in DOC
    assert "as f:" not in DOC

def test_pid_anchors_kept_bench_analytic():
    assert "kp=8, kd=0.55, ki=1.2" in DOC
    assert DOC.count("1.40") == 5 and DOC.count("0.03") == 7
