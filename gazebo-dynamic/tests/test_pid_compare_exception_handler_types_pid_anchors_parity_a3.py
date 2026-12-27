"""#1597 pid_compare.py exception-handler types vs PID.md anchors (static).

AST/text only; target code is never imported or executed. Bench layer is
analytic, not measured; PD seed 42 is not claimed.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/pid_compare.py").read_text()
DOC = (ROOT / "gazebo-dynamic/PID.md").read_text()
TREE = ast.parse(SRC)
HANDLERS = [n for n in ast.walk(TREE) if isinstance(n, ast.ExceptHandler)]

def test_handler_set_empty_no_bare():
    assert HANDLERS == []
    assert sum(isinstance(n, ast.Try) for n in ast.walk(TREE)) == 0
    assert "except" not in SRC

def test_no_raise_or_custom_exception():
    assert not [n for n in ast.walk(TREE) if isinstance(n, ast.Raise)]
    assert not [n for n in ast.walk(TREE) if isinstance(n, ast.ClassDef)]

def test_doc_exception_anchors_empty():
    toks = sorted(set(re.findall(
        r"\b[A-Za-z_][A-Za-z0-9_]*(?:Error|Exception|Exit|Interrupt)\b", DOC)))
    assert toks == []
    # sole 'except' is prose ("identical except ki"), not a handler anchor
    assert DOC.count("except") == 1
    assert "## Tuning (identical except ki)" in DOC
    assert DOC.count("pid_compare") == 7

def test_empty_empty_parity_pinned():
    assert HANDLERS == [] and "Error" not in DOC and "Exception" not in DOC

def test_gain_cap_clamp_anchors_kept():
    assert "kp=8, kd=0.55, ki=1.2" in DOC
    assert DOC.count("1.40") == 5 and DOC.count("6/6") == 4
    assert "integral clamp ±0.03" in DOC and "0.036 N·m" in DOC
    assert abs(1.2 * 0.03 - 0.036) < 1e-12
