"""2508 sweep.py if-statement count/test roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Count/roots are AST If
nodes and test-expression root names; documented set is exact
sweep if-statement anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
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
def test_exact_if_count(): assert len(NODES)==9
def test_exact_if_rows(): assert ROWS==[(97, 'UnaryOp', 'row', False), (100, 'Compare', 'per_color', False), (132, 'UnaryOp', 'force', False), (134, 'Name', 'reasons', False), (180, 'Attribute', 'args', True), (194, 'Name', 'ok', False), (221, 'Compare', 'args', False), (223, 'Compare', 'args', False), (230, 'Compare', '__name__', False)]
def test_exact_test_root_list(): assert ROOTS==['row', 'per_color', 'force', 'reasons', 'args', 'ok', 'args', 'args', '__name__']
def test_exact_test_root_set(): assert sorted({r for r in ROOTS if r})==['__name__', 'args', 'force', 'ok', 'per_color', 'reasons', 'row']
def test_doc_if_anchors_and_values():
    assert re.findall(r'(?i)if[- ]statement',DOC)==[]
    assert 'sweep if-statement' not in DOC.lower()
    assert '12/12 verified' in DOC
    assert '10.36 s/cube' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
