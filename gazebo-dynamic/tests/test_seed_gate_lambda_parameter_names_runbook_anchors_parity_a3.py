"""1753 seed_gate.py lambda parameter names vs RUNBOOK.md anchors (static).
AST/text only; target never imported/executed. Cap 1.40/6/6 anchors kept; seed_gate unnamed in RUNBOOK.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/seed_gate.py").read_text()
DOC = (ROOT / "gazebo-dynamic/RUNBOOK.md").read_text()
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
EXPECTED = []

def test_exact_lambda_parameter_signatures():
    assert LAMBDAS == EXPECTED
def test_exact_parameter_names_in_order():
    assert PARAMS == []
def test_exact_parameter_name_set_and_count():
    assert sorted(set(PARAMS)) == []
    assert len(LAMBDAS) == 0
def test_doc_has_no_lambda_anchors():
    # Empty/empty parity: no lambdas in code, none documented.
    assert not re.search(r"(?i)\blambda\b", DOC)
    assert len(re.findall(r"(?i)\blambda\b", SRC)) == 0
def test_value_anchors_kept():
    assert "DEFAULT_SEEDS = (7, 42)" in SRC and "DEFAULT_CAP = 1.40" in SRC
    assert DOC.count("1.40") == 2 and DOC.count("6/6") == 3 and "seed_gate" not in DOC
