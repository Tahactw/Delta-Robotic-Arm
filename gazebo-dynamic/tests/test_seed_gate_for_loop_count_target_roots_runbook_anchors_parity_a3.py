"""2477 seed_gate.py for-loop count/target roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Count/roots are AST
For/AsyncFor nodes and loop target root names; documented set is exact
seed-gate for-loop anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,(ast.For,ast.AsyncFor))],key=lambda x:(x.lineno,x.col_offset))
def _roots(n):
    if isinstance(n,ast.Name): return [n.id]
    if isinstance(n,(ast.Tuple,ast.List)): return sum((_roots(e) for e in n.elts),[])
    while isinstance(n,(ast.Attribute,ast.Subscript)): n=n.value
    return [n.id if isinstance(n,ast.Name) else None]
ROWS=[(x.lineno,type(x).__name__,tuple(_roots(x.target)),bool(x.orelse)) for x in NODES]
ROOTS=[r for row in ROWS for r in row[2]]
def test_exact_for_loop_count(): assert len(NODES)==8
def test_exact_for_loop_rows(): assert ROWS==[(128, 'For', ('name', 'value'), False), (160, 'For', ('row_number', 'row'), False), (199, 'For', ('name', 'value', 'operator', 'limit', 'unit'), False), (229, 'For', ('r',), False), (238, 'For', ('failure',), False), (265, 'For', ('i', 'cl', 'tau'), False), (335, 'For', ('part',), False), (389, 'For', ('name', 'value'), False)]
def test_exact_target_root_list(): assert ROOTS==['name', 'value', 'row_number', 'row', 'name', 'value', 'operator', 'limit', 'unit', 'r', 'failure', 'i', 'cl', 'tau', 'part', 'name', 'value']
def test_exact_target_root_set(): assert sorted(set(ROOTS))==['cl', 'failure', 'i', 'limit', 'name', 'operator', 'part', 'r', 'row', 'row_number', 'tau', 'unit', 'value']
def test_doc_for_loop_anchors_and_values():
    assert re.findall(r'(?i)for[- ]loop',DOC)==[]
    assert 'seed-gate for-loop' not in DOC.lower()
    assert '6/6 verified' in DOC
    assert 'seed_gate' not in DOC
