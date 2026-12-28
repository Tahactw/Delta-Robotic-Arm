"""2598 sweep.py function-definition count/name roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Count/roots are AST
FunctionDef/AsyncFunctionDef nodes and their name roots; documented set
is exact sweep function-definition anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,(ast.FunctionDef,ast.AsyncFunctionDef))],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,type(x).__name__,x.name) for x in NODES]
ROOTS=[x.name for x in NODES]
def test_exact_function_definition_count(): assert len(NODES)==6
def test_exact_function_definition_rows(): assert ROWS==[(62, 'FunctionDef', 'write_csv'), (72, 'FunctionDef', 'analytic'), (84, 'FunctionDef', 'preflight_point'), (114, 'FunctionDef', 'run_point'), (179, 'FunctionDef', 'gazebo'), (202, 'FunctionDef', 'main')]
def test_exact_function_name_root_list(): assert ROOTS==['write_csv', 'analytic', 'preflight_point', 'run_point', 'gazebo', 'main']
def test_exact_function_name_root_set(): assert sorted(set(ROOTS))==['analytic', 'gazebo', 'main', 'preflight_point', 'run_point', 'write_csv']
def test_doc_function_definition_anchors_and_values():
    assert re.findall(r'(?i)function[- ]definition',DOC)==[]
    assert re.findall(r'(?i)functiondef',DOC)==[]
    assert 'sweep function-definition' not in DOC.lower()
    assert '12/12 verified' in DOC
    assert 'cycle 10.36 s/cube' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
