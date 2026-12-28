"""2478 sweep.py for-loop count/target roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Count/roots are AST
For/AsyncFor nodes and loop target root names; documented set is exact
sweep for-loop anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,(ast.For,ast.AsyncFor))],key=lambda x:(x.lineno,x.col_offset))
def _roots(n):
    if isinstance(n,ast.Name): return [n.id]
    if isinstance(n,(ast.Tuple,ast.List)): return sum((_roots(e) for e in n.elts),[])
    while isinstance(n,(ast.Attribute,ast.Subscript)): n=n.value
    return [n.id if isinstance(n,ast.Name) else None]
ROWS=[(x.lineno,type(x).__name__,tuple(_roots(x.target)),bool(x.orelse)) for x in NODES]
ROOTS=[r for row in ROWS for r in row[2]]
def test_exact_for_loop_count(): assert len(NODES)==1
def test_exact_for_loop_rows(): assert ROWS==[(188, 'For', ('belt', 'mass', 'gap', 'colors', 'cubes'), False)]
def test_exact_target_root_list(): assert ROOTS==['belt', 'mass', 'gap', 'colors', 'cubes']
def test_exact_target_root_set(): assert sorted(set(ROOTS))==['belt', 'colors', 'cubes', 'gap', 'mass']
def test_doc_for_loop_anchors_and_values():
    assert re.findall(r'(?i)for[- ]loop',DOC)==[]
    assert 'sweep for-loop' not in DOC.lower()
    assert 'cycle 10.36 s/cube' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
