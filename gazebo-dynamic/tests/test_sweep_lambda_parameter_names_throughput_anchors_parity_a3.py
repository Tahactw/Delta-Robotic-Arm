"""1754 sweep.py lambda parameter names vs THROUGHPUT.md anchors (static).
AST/text only; target never imported/executed. Measured anchors are Dash gate record, not re-measured.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/sweep.py").read_text()
DOC = (ROOT / "gazebo-dynamic/THROUGHPUT.md").read_text()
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
EXPECTED = [((), ('r',), None, (), None, 0, ())]

def test_exact_lambda_parameter_signatures():
    assert LAMBDAS == EXPECTED
def test_exact_parameter_names_in_order():
    assert PARAMS == ['r']
def test_exact_parameter_name_set_and_count():
    assert sorted(set(PARAMS)) == ['r']
    assert len(LAMBDAS) == 1
def test_doc_has_no_lambda_anchors():
    # Code-only divergence: lambda exists, doc documents none.
    assert not re.search(r"(?i)\blambda\b", DOC)
    assert len(re.findall(r"(?i)\blambda\b", SRC)) == 1
def test_value_anchors_kept():
    assert "BELTS = (0.100, 0.150, 0.200)" in SRC and "GAPS = (4.6, 7.57, 9.0, 11.0)" in SRC
    assert DOC.count("12/12") == 2 and DOC.count("10.36") == 2 and DOC.count("0.79%") == 2 and DOC.count("13.0") == 1
