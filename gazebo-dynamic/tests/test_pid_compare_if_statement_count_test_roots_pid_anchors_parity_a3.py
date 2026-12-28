"""2506 pid_compare.py if-statement count/test roots vs PID.md (static).
AST/text only; target never imported/executed. Count/roots are AST If
nodes and test-expression root names; documented set is exact
pid-compare if-statement anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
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
def test_exact_if_count(): assert len(NODES)==2
def test_exact_if_rows(): assert ROWS==[(86, 'UnaryOp', 'r', False), (168, 'Compare', '__name__', False)]
def test_exact_test_root_list(): assert ROOTS==['r', '__name__']
def test_exact_test_root_set(): assert sorted({r for r in ROOTS if r})==['__name__', 'r']
def test_doc_if_anchors_and_values():
    assert re.findall(r'(?i)if[- ]statement',DOC)==[]
    assert 'pid-compare if-statement' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
