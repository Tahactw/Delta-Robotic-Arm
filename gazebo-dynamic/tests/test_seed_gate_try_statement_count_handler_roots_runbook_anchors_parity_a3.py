"""2567 seed_gate.py try-statement count/handler roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Count/roots are AST Try
nodes and except-handler type root names; documented set is exact
seed-gate try-statement anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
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
def test_exact_try_count(): assert len(NODES)==6
def test_exact_try_rows(): assert ROWS==[(114, ((116, 'Tuple', ('OSError', 'UnicodeDecodeError', 'json'), 'exc'),), False, False), (135, ((137, 'Tuple', ('TypeError', 'ValueError'), None),), False, False), (151, ((168, 'Tuple', ('OSError', 'UnicodeDecodeError', 'csv'), 'exc'),), False, False), (287, ((289, 'Name', ('DataError',), 'exc'),), False, False), (339, ((341, 'Name', ('ValueError',), None),), False, False), (404, ((407, 'Name', ('DataError',), 'exc'),), False, False)]
def test_exact_handler_root_list(): assert ROOTS==['OSError', 'UnicodeDecodeError', 'json', 'TypeError', 'ValueError', 'OSError', 'UnicodeDecodeError', 'csv', 'DataError', 'ValueError', 'DataError']
def test_exact_handler_root_set(): assert sorted({r for r in ROOTS if r})==['DataError', 'OSError', 'TypeError', 'UnicodeDecodeError', 'ValueError', 'csv', 'json']
def test_doc_try_anchors_and_values():
    assert re.findall(r'(?i)try[- ]statement',DOC)==[]
    assert 'seed-gate try-statement' not in DOC.lower()
    assert 'seed_gate' not in DOC
    assert '6/6 verified' in DOC
    assert '1.40 N·m' in DOC
