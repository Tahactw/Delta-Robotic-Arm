"""1752 pid_compare.py lambda parameter names vs PID.md anchors (static).
AST/text only; target never imported/executed. Bench analytic; PD seed 42 not claimed.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/pid_compare.py").read_text()
DOC = (ROOT / "gazebo-dynamic/PID.md").read_text()
TREE = ast.parse(SRC)
def _lambdas():
    out = []
    for node in ast.walk(TREE):
        if isinstance(node, ast.Lambda):
            a = node.args
            out.append((node.lineno, node.col_offset,
                tuple(x.arg for x in a.posonlyargs), tuple(x.arg for x in a.args),
                a.vararg.arg if a.vararg else None,
                tuple(x.arg for x in a.kwonlyargs),
                a.kwarg.arg if a.kwarg else None,
                len(a.defaults), tuple(x is not None for x in a.kw_defaults)))
    return [(pos, kw, var, kwonly, kwarg, ndef, kwdef)
            for _, _, pos, kw, var, kwonly, kwarg, ndef, kwdef in sorted(out)]
LAMBDAS = _lambdas()
PARAMS = [p for pos, kw, var, kwonly, kwarg, _, _ in LAMBDAS
          for p in pos + kw + ((var,) if var else ()) + kwonly + ((kwarg,) if kwarg else ())]
EXPECTED = [((), ('x',), None, (), None, 0, ()), ((), ('x',), None, (), None, 0, ()), ((), ('x',), None, (), None, 0, ())]

def test_exact_lambda_parameter_signatures():
    assert LAMBDAS == EXPECTED
def test_exact_parameter_names_in_order():
    assert PARAMS == ['x', 'x', 'x']
def test_exact_parameter_name_set_and_count():
    assert sorted(set(PARAMS)) == ['x']
    assert len(LAMBDAS) == 3
def test_doc_has_no_lambda_anchors():
    # Code-only divergence: lambdas exist, doc documents none.
    assert not re.search(r"(?i)\blambda\b", DOC)
    assert len(re.findall(r"(?i)\blambda\b", SRC)) == 3
def test_value_anchors_kept():
    assert "KP, KD, KI_PID = 8.0, 0.55, 1.2" in SRC and "INTEGRAL_CLAMP = 0.03" in SRC
    assert DOC.count("ki=1.2") == 1 and DOC.count("1.40") == 5
