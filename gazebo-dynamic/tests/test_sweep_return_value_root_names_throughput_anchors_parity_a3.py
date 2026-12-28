"""2237 sweep.py return value root names vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Row = (value node type,
first value Name root or None, all value Name roots); Return nodes in
source order.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.Return):
            if x.value is None: rows.append((x.lineno,x.col_offset,("None",None,())))
            else:
                r=tuple(v.id for v in ast.walk(x.value) if isinstance(v,ast.Name))
                rows.append((x.lineno,x.col_offset,(type(x.value).__name__,r[0] if r else None,r)))
    return [r for _,_,r in sorted(rows)]
ROWS=_rows();VALUES=[r[1] for r in ROWS]
def test_exact_count(): assert len(ROWS)==6
def test_exact_rows(): assert ROWS==[('Constant', None, ()), ('Name', 'reasons', ('reasons',)), ('Name', 'row', ('row',)), ('Name', 'row', ('row',)), ('Constant', None, ()), ('IfExp', 'args', ('args', 'analytic', 'gazebo', 'args', 'args'))]
def test_exact_value_type_order(): assert [r[0] for r in ROWS]==['Constant', 'Name', 'Name', 'Name', 'Constant', 'IfExp']
def test_exact_value_root_set_and_none_count():
    assert {x for x in VALUES if x}=={'reasons', 'row', 'args'}
    assert VALUES.count(None)==2
def test_doc_return_anchors_and_values():
    assert re.findall(r'(?i)return\w*',DOC)==[]
    assert 'sweep return' not in DOC.lower()
    assert '12/12' in DOC and '10.36' in DOC and '0.79%' in DOC and '13.0' in DOC
