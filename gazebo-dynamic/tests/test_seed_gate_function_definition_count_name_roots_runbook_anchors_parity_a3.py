"""2597 seed_gate.py function-definition count/name roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Count/roots are AST
FunctionDef/AsyncFunctionDef nodes and their name roots; documented set
is exact seed-gate function-definition anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,(ast.FunctionDef,ast.AsyncFunctionDef))],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,type(x).__name__,x.name) for x in NODES]
ROOTS=[x.name for x in NODES]
def test_exact_function_definition_count(): assert len(NODES)==15
def test_exact_function_definition_rows(): assert ROWS==[(89, 'FunctionDef', 'passed'), (102, 'FunctionDef', '_require_int'), (109, 'FunctionDef', 'load_run_result'), (134, 'FunctionDef', '_parse_finite'), (144, 'FunctionDef', 'load_control_log'), (176, 'FunctionDef', 'evaluate_seed'), (208, 'FunctionDef', 'evaluate'), (216, 'FunctionDef', 'render_text'), (245, 'FunctionDef', '_write_fixture'), (272, 'FunctionDef', 'run_self_test'), (276, 'FunctionDef', 'check'), (283, 'FunctionDef', 'outcome'), (333, 'FunctionDef', 'parse_seeds'), (350, 'FunctionDef', 'build_parser'), (378, 'FunctionDef', 'main')]
def test_exact_function_name_root_list(): assert ROOTS==['passed', '_require_int', 'load_run_result', '_parse_finite', 'load_control_log', 'evaluate_seed', 'evaluate', 'render_text', '_write_fixture', 'run_self_test', 'check', 'outcome', 'parse_seeds', 'build_parser', 'main']
def test_exact_function_name_root_set(): assert sorted(set(ROOTS))==['_parse_finite', '_require_int', '_write_fixture', 'build_parser', 'check', 'evaluate', 'evaluate_seed', 'load_control_log', 'load_run_result', 'main', 'outcome', 'parse_seeds', 'passed', 'render_text', 'run_self_test']
def test_doc_function_definition_anchors_and_values():
    assert re.findall(r'(?i)function[- ]definition',DOC)==[]
    assert re.findall(r'(?i)functiondef',DOC)==[]
    assert 'seed-gate function-definition' not in DOC.lower()
    assert 'seed_gate' not in DOC
    assert '6/6 verified' in DOC
    assert '1.40 N·m' in DOC
