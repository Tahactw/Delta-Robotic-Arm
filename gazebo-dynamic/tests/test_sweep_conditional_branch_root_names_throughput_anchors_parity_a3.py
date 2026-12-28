"""2057 sweep.py conditional-expression branch root names vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Row = ((node type, first
Name root or None, all Name roots), ...) for IfExp test/body/orelse,
IfExp nodes in source order.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
def _roots(e): return tuple(x.id for x in ast.walk(e) if isinstance(x,ast.Name))
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.IfExp):
            parts=tuple((type(v).__name__,_roots(v)[0] if _roots(v) else None,_roots(v)) for v in (x.test,x.body,x.orelse))
            rows.append((x.lineno,x.col_offset,-x.end_col_offset,parts))
    return [r for _,_,_,r in sorted(rows,key=lambda t:t[:3])]
ROWS=_rows();FLAT=[o[1] for r in ROWS for o in r]
def test_exact_count(): assert len(ROWS)==3
def test_exact_rows(): assert ROWS==[(('Name', 'rows', ('rows',)), ('Call', 'list', ('list', 'rows')), ('List', None, ())), (('Attribute', 'args', ('args',)), ('Constant', None, ()), ('Constant', None, ())), (('Attribute', 'args', ('args',)), ('Call', 'analytic', ('analytic', 'args')), ('Call', 'gazebo', ('gazebo', 'args')))]
def test_exact_flat_branch_root_order(): assert FLAT==['rows', 'list', None, 'args', None, None, 'args', 'analytic', 'gazebo']
def test_exact_branch_root_set_and_none_count():
    assert {x for x in FLAT if x}==set(['analytic', 'args', 'gazebo', 'list', 'rows'])
    assert FLAT.count(None)==3
def test_doc_conditional_anchors_and_values():
    assert re.findall(r'(?i)conditional|ifexp|ternary',DOC)==[]
    assert 'sweep conditional' not in DOC.lower()
    assert '12/12' in DOC and '10.36' in DOC and '0.79' in DOC and '13.0' in DOC
