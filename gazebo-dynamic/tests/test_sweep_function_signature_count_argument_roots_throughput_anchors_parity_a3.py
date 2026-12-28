"""2868 sweep.py function-signature count/argument roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Rows are AST
FunctionDef/AsyncFunctionDef arguments: (line,kind,name,named,posonly,
positional,kwonly,vararg,kwarg,defaults,kw-defaults-present,
positional names,kwonly names); documented set is exact sweep
function-signature anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,(ast.FunctionDef,ast.AsyncFunctionDef))],key=lambda x:(x.lineno,x.col_offset))
def _row(x):
    a=x.args
    return (x.lineno,type(x).__name__,x.name,len(a.posonlyargs)+len(a.args)+len(a.kwonlyargs),len(a.posonlyargs),len(a.args),len(a.kwonlyargs),a.vararg.arg if a.vararg else None,a.kwarg.arg if a.kwarg else None,len(a.defaults),sum(v is not None for v in a.kw_defaults),tuple(v.arg for v in a.posonlyargs+a.args),tuple(v.arg for v in a.kwonlyargs))
ROWS=[_row(x) for x in NODES]
EXPECTED_ROWS=[(62, 'FunctionDef', 'write_csv', 2, 0, 2, 0, None, None, 0, 0, ('path', 'rows'), ()), (72, 'FunctionDef', 'analytic', 1, 0, 1, 0, None, None, 0, 0, ('out',), ()), (84, 'FunctionDef', 'preflight_point', 5, 0, 5, 0, None, None, 0, 0, ('belt', 'mass_g', 'gap', 'cubes', 'n_colors'), ()), (114, 'FunctionDef', 'run_point', 8, 0, 8, 0, None, None, 2, 0, ('belt', 'mass_g', 'gap', 'seed', 'cubes', 'timeout_s', 'n_colors', 'force'), ()), (179, 'FunctionDef', 'gazebo', 1, 0, 1, 0, None, None, 0, 0, ('args',), ()), (202, 'FunctionDef', 'main', 1, 0, 1, 0, None, None, 1, 0, ('argv',), ())]
def test_exact_function_count(): assert len(NODES)==6
def test_exact_signature_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_argument_totals():
    totals=(len(ROWS),sum(r[3] for r in ROWS),sum(r[4] for r in ROWS),sum(r[6] for r in ROWS),sum(r[7] is not None for r in ROWS),sum(r[8] is not None for r in ROWS),sum(r[9] for r in ROWS),sum(r[10] for r in ROWS))
    assert totals==(6, 18, 0, 0, 0, 0, 3, 0)
def test_exact_arg_count_roots():
    assert dict(sorted(collections.Counter(str(r[3]) for r in ROWS).items()))=={'1': 3, '2': 1, '5': 1, '8': 1}
    assert sorted(set(r[1] for r in ROWS))==['FunctionDef']
def test_doc_function_signature_anchors_and_values():
    assert re.findall(r'(?i)function[- ]signature',DOC)==[]
    assert 'sweep function-signature' not in DOC.lower()
    assert re.findall(r'(?i)\bsignature\w*\b',DOC)==[]
    assert re.findall(r'(?i)\bfunction\w*\b',DOC)==[]
    assert '12/12 verified' in DOC
    assert 'cycle 10.36 s/cube' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
