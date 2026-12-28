"""2566 pid_compare.py try-statement count/handler roots vs PID.md (static).
AST/text only; target never imported/executed. Count/roots are AST Try
nodes and except-handler type root names; documented set is exact
pid-compare try-statement anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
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
def test_exact_try_count(): assert len(NODES)==0
def test_exact_try_rows(): assert ROWS==[]
def test_exact_handler_root_list(): assert ROOTS==[]
def test_exact_handler_root_set(): assert sorted({r for r in ROOTS if r})==[]
def test_doc_try_anchors_and_values():
    assert re.findall(r'(?i)try[- ]statement',DOC)==[]
    assert 'pid-compare try-statement' not in DOC.lower()
    assert re.findall(r'(?i)\bexcept\b',DOC)==['except']  # 'identical except ki' prose only
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
