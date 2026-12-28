"""2866 pid_compare.py function-signature count/argument roots vs PID.md (static).
AST/text only; target never imported/executed. Rows are AST
FunctionDef/AsyncFunctionDef arguments: (line,kind,name,named,posonly,
positional,kwonly,vararg,kwarg,defaults,kw-defaults-present,
positional names,kwonly names); documented set is exact pid-compare
function-signature anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,(ast.FunctionDef,ast.AsyncFunctionDef))],key=lambda x:(x.lineno,x.col_offset))
def _row(x):
    a=x.args
    return (x.lineno,type(x).__name__,x.name,len(a.posonlyargs)+len(a.args)+len(a.kwonlyargs),len(a.posonlyargs),len(a.args),len(a.kwonlyargs),a.vararg.arg if a.vararg else None,a.kwarg.arg if a.kwarg else None,len(a.defaults),sum(v is not None for v in a.kw_defaults),tuple(v.arg for v in a.posonlyargs+a.args),tuple(v.arg for v in a.kwonlyargs))
ROWS=[_row(x) for x in NODES]
EXPECTED_ROWS=[(33, 'FunctionDef', 'plant_coeffs', 1, 0, 1, 0, None, None, 0, 0, ('payload_kg',), ()), (43, 'FunctionDef', 'run_step', 2, 0, 2, 0, None, None, 0, 0, ('ki', 'payload_kg'), ()), (81, 'FunctionDef', 'parse_gazebo_log', 1, 0, 1, 0, None, None, 0, 0, ('path',), ()), (84, 'FunctionDef', 'stats', 1, 0, 1, 0, None, None, 0, 0, ('sel',), ()), (106, 'FunctionDef', 'main', 0, 0, 0, 0, None, None, 0, 0, (), ())]
def test_exact_function_count(): assert len(NODES)==5
def test_exact_signature_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_argument_totals():
    totals=(len(ROWS),sum(r[3] for r in ROWS),sum(r[4] for r in ROWS),sum(r[6] for r in ROWS),sum(r[7] is not None for r in ROWS),sum(r[8] is not None for r in ROWS),sum(r[9] for r in ROWS),sum(r[10] for r in ROWS))
    assert totals==(5, 5, 0, 0, 0, 0, 0, 0)
def test_exact_arg_count_roots():
    assert dict(sorted(collections.Counter(str(r[3]) for r in ROWS).items()))=={'0': 1, '1': 3, '2': 1}
    assert sorted(set(r[1] for r in ROWS))==['FunctionDef']
def test_doc_function_signature_anchors_and_values():
    assert re.findall(r'(?i)function[- ]signature',DOC)==[]
    assert 'pid-compare function-signature' not in DOC.lower()
    assert re.findall(r'(?i)\bsignature\w*\b',DOC)==[]
    assert re.findall(r'(?i)\bfunction\w*\b',DOC)==[]
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
