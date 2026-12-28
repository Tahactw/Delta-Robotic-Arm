"""2867 seed_gate.py function-signature count/argument roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Rows are AST
FunctionDef/AsyncFunctionDef arguments: (line,kind,name,named,posonly,
positional,kwonly,vararg,kwarg,defaults,kw-defaults-present,
positional names,kwonly names); documented set is exact seed-gate
function-signature anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,(ast.FunctionDef,ast.AsyncFunctionDef))],key=lambda x:(x.lineno,x.col_offset))
def _row(x):
    a=x.args
    return (x.lineno,type(x).__name__,x.name,len(a.posonlyargs)+len(a.args)+len(a.kwonlyargs),len(a.posonlyargs),len(a.args),len(a.kwonlyargs),a.vararg.arg if a.vararg else None,a.kwarg.arg if a.kwarg else None,len(a.defaults),sum(v is not None for v in a.kw_defaults),tuple(v.arg for v in a.posonlyargs+a.args),tuple(v.arg for v in a.kwonlyargs))
ROWS=[_row(x) for x in NODES]
EXPECTED_ROWS=[(89, 'FunctionDef', 'passed', 1, 0, 1, 0, None, None, 0, 0, ('self',), ()), (102, 'FunctionDef', '_require_int', 3, 0, 3, 0, None, None, 0, 0, ('data', 'key', 'path'), ()), (109, 'FunctionDef', 'load_run_result', 2, 0, 2, 0, None, None, 0, 0, ('results_dir', 'seed'), ()), (134, 'FunctionDef', '_parse_finite', 4, 0, 4, 0, None, None, 0, 0, ('raw', 'path', 'column', 'row_number'), ()), (144, 'FunctionDef', 'load_control_log', 3, 0, 3, 0, None, None, 0, 0, ('results_dir', 'seed', 'cap'), ()), (176, 'FunctionDef', 'evaluate_seed', 3, 0, 3, 0, None, None, 0, 0, ('results_dir', 'seed', 'thresholds'), ()), (208, 'FunctionDef', 'evaluate', 3, 0, 3, 0, None, None, 0, 0, ('results_dir', 'seeds', 'thresholds'), ()), (216, 'FunctionDef', 'render_text', 2, 0, 2, 0, None, None, 0, 0, ('results', 'thresholds'), ()), (245, 'FunctionDef', '_write_fixture', 10, 0, 2, 8, None, None, 1, 8, ('directory', 'seed'), ('cubes', 'sorted_cubes', 'verified', 'closure', 'taus', 'result_text', 'write_result', 'write_log')), (272, 'FunctionDef', 'run_self_test', 0, 0, 0, 0, None, None, 0, 0, (), ()), (276, 'FunctionDef', 'check', 3, 0, 3, 0, None, None, 1, 0, ('name', 'condition', 'detail'), ()), (283, 'FunctionDef', 'outcome', 0, 0, 0, 0, None, 'fixture', 0, 0, (), ()), (333, 'FunctionDef', 'parse_seeds', 1, 0, 1, 0, None, None, 0, 0, ('raw',), ()), (350, 'FunctionDef', 'build_parser', 0, 0, 0, 0, None, None, 0, 0, (), ()), (378, 'FunctionDef', 'main', 1, 0, 1, 0, None, None, 1, 0, ('argv',), ())]
def test_exact_function_count(): assert len(NODES)==15
def test_exact_signature_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_argument_totals():
    totals=(len(ROWS),sum(r[3] for r in ROWS),sum(r[4] for r in ROWS),sum(r[6] for r in ROWS),sum(r[7] is not None for r in ROWS),sum(r[8] is not None for r in ROWS),sum(r[9] for r in ROWS),sum(r[10] for r in ROWS))
    assert totals==(15, 36, 0, 8, 0, 1, 3, 8)
def test_exact_arg_count_roots():
    assert dict(sorted(collections.Counter(str(r[3]) for r in ROWS).items()))=={'0': 3, '1': 3, '10': 1, '2': 2, '3': 5, '4': 1}
    assert sorted(set(r[1] for r in ROWS))==['FunctionDef']
def test_doc_function_signature_anchors_and_values():
    assert re.findall(r'(?i)function[- ]signature',DOC)==[]
    assert 'seed-gate function-signature' not in DOC.lower()
    assert re.findall(r'(?i)\bsignature\w*\b',DOC)==[]
    assert re.findall(r'(?i)\bfunction\w*\b',DOC)==[]
    assert 'seed_gate' not in DOC
    assert '6/6 verified' in DOC
    assert '1.40 N·m' in DOC
