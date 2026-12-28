"""2507 seed_gate.py if-statement count/test roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Count/roots are AST If
nodes and test-expression root names; documented set is exact
seed-gate if-statement anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.If)],key=lambda x:(x.lineno,x.col_offset))
def _root(n):
    while isinstance(n,(ast.Attribute,ast.Subscript,ast.Call)):
        n=n.func if isinstance(n,ast.Call) else n.value
    return n.id if isinstance(n,ast.Name) else None
def _troot(n):
    if isinstance(n,ast.BoolOp): return _troot(n.values[0])
    if isinstance(n,ast.Compare): return _troot(n.left)
    if isinstance(n,ast.UnaryOp): return _troot(n.operand)
    if isinstance(n,ast.BinOp): return _troot(n.left)
    if isinstance(n,ast.IfExp): return _troot(n.test)
    return _root(n)
ROWS=[(x.lineno,type(x.test).__name__,_troot(x.test),bool(x.orelse)) for x in NODES]
ROOTS=[r[2] for r in ROWS]
def test_exact_if_count(): assert len(NODES)==27
def test_exact_if_rows(): assert ROWS==[(104, 'BoolOp', 'isinstance', False), (112, 'UnaryOp', 'path', False), (118, 'UnaryOp', 'isinstance', False), (121, 'BoolOp', 'file_seed', False), (126, 'Compare', 'cubes', False), (129, 'UnaryOp', None, False), (139, 'UnaryOp', 'math', False), (147, 'UnaryOp', 'path', False), (155, 'Compare', None, False), (158, 'UnaryOp', 'torque_columns', False), (166, 'Call', 'any', False), (170, 'UnaryOp', 'closure', False), (201, 'Name', 'failed', False), (209, 'UnaryOp', 'results_dir', False), (211, 'UnaryOp', 'seeds', False), (258, 'Name', 'write_result', False), (263, 'Name', 'write_log', False), (278, 'UnaryOp', 'condition', False), (337, 'UnaryOp', 'part', False), (343, 'Compare', 'seed', False), (345, 'UnaryOp', 'seeds', False), (380, 'Attribute', 'args', False), (390, 'BoolOp', 'math', False), (393, 'Compare', 'thresholds', False), (396, 'BoolOp', 'thresholds', False), (410, 'Attribute', 'args', True), (421, 'Compare', '__name__', False)]
def test_exact_test_root_list(): assert ROOTS==['isinstance', 'path', 'isinstance', 'file_seed', 'cubes', None, 'math', 'path', None, 'torque_columns', 'any', 'closure', 'failed', 'results_dir', 'seeds', 'write_result', 'write_log', 'condition', 'part', 'seed', 'seeds', 'args', 'math', 'thresholds', 'thresholds', 'args', '__name__']
def test_exact_test_root_set(): assert sorted({r for r in ROOTS if r})==['__name__', 'any', 'args', 'closure', 'condition', 'cubes', 'failed', 'file_seed', 'isinstance', 'math', 'part', 'path', 'results_dir', 'seed', 'seeds', 'thresholds', 'torque_columns', 'write_log', 'write_result']
def test_doc_if_anchors_and_values():
    assert re.findall(r'(?i)if[- ]statement',DOC)==[]
    assert 'seed-gate if-statement' not in DOC.lower()
    assert '6/6 verified' in DOC
    assert '1.40' in DOC
    assert 'seed_gate' not in DOC
