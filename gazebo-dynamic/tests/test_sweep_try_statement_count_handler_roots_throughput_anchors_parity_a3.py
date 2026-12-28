"""2568 sweep.py try-statement count/handler roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Count/roots are AST Try
nodes and except-handler type root names; documented set is exact
sweep try-statement anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.Try)],key=lambda x:(x.lineno,x.col_offset))
def _roots(n):
    if n is None: return []
    if isinstance(n,ast.Tuple):
        out=[]
        for e in n.elts: out+=_roots(e)
        return out
    while isinstance(n,(ast.Attribute,ast.Subscript,ast.Call)):
        n=n.func if isinstance(n,ast.Call) else n.value
    return [n.id] if isinstance(n,ast.Name) else [None]
ROWS=[(x.lineno,tuple((h.lineno,type(h.type).__name__ if h.type else None,tuple(_roots(h.type)),h.name) for h in x.handlers),bool(x.orelse),bool(x.finalbody)) for x in NODES]
ROOTS=[r for x in NODES for h in x.handlers for r in _roots(h.type)]
def test_exact_try_count(): assert len(NODES)==2
def test_exact_try_rows(): assert ROWS==[(104, ((109, 'Name', ('ValueError',), 'exc'),), False, False), (140, ((172, 'Name', ('Exception',), 'exc'),), False, False)]
def test_exact_handler_root_list(): assert ROOTS==['ValueError', 'Exception']
def test_exact_handler_root_set(): assert sorted({r for r in ROOTS if r})==['Exception', 'ValueError']
def test_doc_try_anchors_and_values():
    assert re.findall(r'(?i)try[- ]statement',DOC)==[]
    assert 'sweep try-statement' not in DOC.lower()
    assert 'MEASURED-VERIFIED 12/12' in DOC
    assert 'cycle 10.36 s/cube' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
