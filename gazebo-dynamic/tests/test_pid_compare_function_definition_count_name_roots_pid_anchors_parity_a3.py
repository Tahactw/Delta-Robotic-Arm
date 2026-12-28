"""2596 pid_compare.py function-definition count/name roots vs PID.md (static).
AST/text only; target never imported/executed. Count/roots are AST
FunctionDef/AsyncFunctionDef nodes and their name roots; documented set
is exact pid-compare function-definition anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,(ast.FunctionDef,ast.AsyncFunctionDef))],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,type(x).__name__,x.name) for x in NODES]
ROOTS=[x.name for x in NODES]
def test_exact_function_definition_count(): assert len(NODES)==5
def test_exact_function_definition_rows(): assert ROWS==[(33, 'FunctionDef', 'plant_coeffs'), (43, 'FunctionDef', 'run_step'), (81, 'FunctionDef', 'parse_gazebo_log'), (84, 'FunctionDef', 'stats'), (106, 'FunctionDef', 'main')]
def test_exact_function_name_root_list(): assert ROOTS==['plant_coeffs', 'run_step', 'parse_gazebo_log', 'stats', 'main']
def test_exact_function_name_root_set(): assert sorted(set(ROOTS))==['main', 'parse_gazebo_log', 'plant_coeffs', 'run_step', 'stats']
def test_doc_function_definition_anchors_and_values():
    assert re.findall(r'(?i)function[- ]definition',DOC)==[]
    assert re.findall(r'(?i)functiondef',DOC)==[]
    assert 'pid-compare function-definition' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
