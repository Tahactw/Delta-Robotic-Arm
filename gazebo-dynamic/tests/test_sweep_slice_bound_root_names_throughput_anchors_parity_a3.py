"""2087 sweep.py slice bound root names vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Row = (lower, upper, step),
each None if absent else (node type, constant value or None, first Name
root or None, all Name roots); Slice nodes in source order.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
def _roots(e): return tuple(x.id for x in ast.walk(e) if isinstance(x,ast.Name))
def _part(e):
    return None if e is None else (type(e).__name__,e.value if isinstance(e,ast.Constant) else None,_roots(e)[0] if _roots(e) else None,_roots(e))
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.Slice):
            rows.append((x.lineno,x.col_offset,-x.end_col_offset,tuple(_part(v) for v in (x.lower,x.upper,x.step))))
    return [r for _,_,_,r in sorted(rows,key=lambda t:t[:3])]
ROWS=_rows();FLAT=[None if p is None else p[2] for r in ROWS for p in r]
def test_exact_count(): assert len(ROWS)==2
def test_exact_rows(): assert ROWS==[(None,('Constant',300,None,()),None),(None,('Constant',300,None,()),None)]
def test_exact_flat_bound_root_order(): assert FLAT==[None,None,None,None,None,None]
def test_exact_bound_root_set_and_none_count():
    assert {x for x in FLAT if x}==set()
    assert FLAT.count(None)==6
def test_doc_slice_anchors_and_values():
    assert re.findall(r'(?i)slic\w*',DOC)==[]
    assert 'sweep slice' not in DOC.lower()
    assert '12/12' in DOC and '10.36' in DOC and '0.79' in DOC and '13.0' in DOC
