"""1782 pid_compare.py default-argument parameter names vs PID.md anchors (static).
AST/text only; target never imported/executed. Bench analytic; PD seed 42 not claimed.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/pid_compare.py").read_text()
DOC = (ROOT / "gazebo-dynamic/PID.md").read_text()
TREE = ast.parse(SRC)
def _defaults():
    rows = []
    for node in ast.walk(TREE):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda)):
            a = node.args; pos = a.posonlyargs + a.args
            pd = tuple((p.arg, ast.unparse(d)) for p, d in zip(pos[len(pos)-len(a.defaults):], a.defaults)) if a.defaults else ()
            kd = tuple((p.arg, ast.unparse(d)) for p, d in zip(a.kwonlyargs, a.kw_defaults) if d is not None)
            if pd or kd:
                rows.append((node.lineno, node.col_offset, getattr(node, "name", "<lambda>"), pd, kd))
    return [(name, pd, kd) for _, _, name, pd, kd in sorted(rows)]
DEFAULTS = _defaults()
NAMES = [n for _, pd, kd in DEFAULTS for n, _ in pd + kd]
EXPECTED = []
def test_exact_default_argument_signatures():
    assert DEFAULTS == EXPECTED
def test_exact_default_parameter_names():
    assert NAMES == []
def test_function_inventory_has_no_defaults_anywhere():
    funcs = [n for n in ast.walk(TREE) if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))]
    lambdas = [n for n in ast.walk(TREE) if isinstance(n, ast.Lambda)]
    assert [n.name for n in funcs] == ['plant_coeffs', 'run_step', 'parse_gazebo_log', 'main', 'stats'] or sorted(n.name for n in funcs) == sorted(['plant_coeffs', 'run_step', 'parse_gazebo_log', 'main', 'stats'])
    assert len(lambdas) == 3
    assert all(not n.args.defaults and all(d is None for d in n.args.kw_defaults) for n in funcs + lambdas)
def test_doc_default_anchors_are_not_parameter_defaults():
    # Divergence: doc says default(s) 4x (gains/env/log), code has zero default-argument parameters.
    assert len(re.findall(r"(?i)\bdefault", DOC)) == 4
    for name in ('plant_coeffs', 'run_step', 'parse_gazebo_log'):
        assert name not in DOC
def test_value_anchors_kept():
    assert "kp=8, kd=0.55, ki=1.2" in DOC and "hard cap 1.40" in DOC and "±0.03" in DOC
    assert "PD seed 42 | interrupted by VM restart, not claimed" in DOC
