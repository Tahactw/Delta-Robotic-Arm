"""1904 sweep.py subscript index root names vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Row = (value root, slice
node type, first Name root in slice/index or None, all slice Name roots),
Subscript nodes in source order (nested/annotation subscripts included).
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
def _roots(e): return tuple(x.id for x in ast.walk(e) if isinstance(x,ast.Name))
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.Subscript):
            vr=_roots(x.value);sr=_roots(x.slice)
            rows.append((x.lineno,x.col_offset,-x.end_col_offset,(vr[0] if vr else None,type(x.slice).__name__,sr[0] if sr else None,sr)))
    return [r for _,_,_,r in sorted(rows,key=lambda t:t[:3])]
ROWS=_rows();FLAT=[r[2] for r in ROWS]
def test_exact_count_and_slice_types():
    assert len(ROWS)==24
    assert dict(collections.Counter(r[1] for r in ROWS))=={'Constant': 22, 'Slice': 2}
def test_exact_rows(): assert ROWS==[('rows', 'Constant', None, ()), ('r', 'Constant', None, ()), ('row', 'Constant', None, ()), ('row', 'Constant', None, ()), ('reasons', 'Slice', None, ()), ('result', 'Constant', None, ()), ('result', 'Constant', None, ()), ('result', 'Constant', None, ()), ('result', 'Constant', None, ()), ('result', 'Constant', None, ()), ('result', 'Constant', None, ()), ('result', 'Constant', None, ()), ('row', 'Constant', None, ()), ('exc', 'Slice', None, ()), ('row', 'Constant', None, ()), ('r', 'Constant', None, ()), ('r', 'Constant', None, ()), ('r', 'Constant', None, ()), ('r', 'Constant', None, ()), ('r', 'Constant', None, ()), ('r', 'Constant', None, ()), ('r', 'Constant', None, ()), ('r', 'Constant', None, ()), ('r', 'Constant', None, ())]
def test_exact_flat_index_root_order(): assert FLAT==[None, None, None, None, None, None, None, None, None, None, None, None, None, None, None, None, None, None, None, None, None, None, None, None]
def test_exact_index_root_set_and_none_count():
    assert {x for x in FLAT if x}==set([])
    assert FLAT.count(None)==24
def test_doc_subscript_anchors_and_values():
    assert re.findall(r"(?i)subscript\w*",DOC)==[]
    assert "sweep subscript" not in DOC.lower()
    assert "MEASURED-VERIFIED 12/12" in DOC and "cycle 10.36 s/cube" in DOC and "saturation 0.79%" in DOC
    assert "13.0 cubes/min claim are withdrawn" in DOC
