"""2476 pid_compare.py for-loop count/target roots vs PID.md (static).
AST/text only; target never imported/executed. Count/roots are AST
For/AsyncFor nodes and loop target root names; documented set is exact
pid-compare for-loop anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,(ast.For,ast.AsyncFor))],key=lambda x:(x.lineno,x.col_offset))
def _roots(n):
    if isinstance(n,ast.Name): return [n.id]
    if isinstance(n,(ast.Tuple,ast.List)): return sum((_roots(e) for e in n.elts),[])
    while isinstance(n,(ast.Attribute,ast.Subscript)): n=n.value
    return [n.id if isinstance(n,ast.Name) else None]
ROWS=[(x.lineno,type(x).__name__,tuple(_roots(x.target)),bool(x.orelse)) for x in NODES]
ROOTS=[r for row in ROWS for r in row[2]]
def test_exact_for_loop_count(): assert len(NODES)==8
def test_exact_for_loop_rows(): assert ROWS==[(50, 'For', ('k',), False), (115, 'For', ('name', 'ki'), False), (116, 'For', ('payload',), False), (122, 'For', ('item',), False), (138, 'For', ('k', 'm'), False), (148, 'For', ('col', 'payload'), False), (149, 'For', ('name',), False), (159, 'For', ('ax',), False)]
def test_exact_target_root_list(): assert ROOTS==['k', 'name', 'ki', 'payload', 'item', 'k', 'm', 'col', 'payload', 'name', 'ax']
def test_exact_target_root_set(): assert sorted(set(ROOTS))==['ax', 'col', 'item', 'k', 'ki', 'm', 'name', 'payload']
def test_doc_for_loop_anchors_and_values():
    assert re.findall(r'(?i)for[- ]loop',DOC)==[]
    assert 'pid-compare for-loop' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
