"""1902 pid_compare.py subscript index root names vs PID.md (static).
AST/text only; target never imported/executed. Row = (value root, slice
node type, first Name root in slice/index or None, all slice Name roots),
Subscript nodes in source order (nested/annotation subscripts included).
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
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
    assert len(ROWS)==33
    assert dict(collections.Counter(r[1] for r in ROWS))=={'Constant': 19, 'JoinedStr': 2, 'Name': 12}
def test_exact_rows(): assert ROWS==[('x', 'Constant', None, ()), ('x', 'JoinedStr', 'i', ('i',)), ('x', 'Constant', None, ()), ('x', 'Constant', None, ()), ('x', 'Constant', None, ()), ('x', 'Constant', None, ()), ('x', 'Constant', None, ()), ('bench', 'Name', 'key', ('key',)), ('series', 'Name', 'key', ('key',)), ('run_step', 'Constant', None, ()), ('gazebo', 'Name', 'label', ('label',)), ('m', 'Name', 'c', ('c',)), ('series', 'JoinedStr', 'name', ('name', 'payload')), ('axes', 'Name', 'col', ('col',)), ('axes', 'Constant', None, ()), ('r', 'Constant', None, ()), ('r', 'Constant', None, ()), ('axes', 'Name', 'col', ('col',)), ('axes', 'Constant', None, ()), ('r', 'Constant', None, ()), ('r', 'Constant', None, ()), ('axes', 'Name', 'col', ('col',)), ('axes', 'Constant', None, ()), ('axes', 'Name', 'col', ('col',)), ('axes', 'Constant', None, ()), ('axes', 'Name', 'col', ('col',)), ('axes', 'Constant', None, ()), ('axes', 'Name', 'col', ('col',)), ('axes', 'Constant', None, ()), ('axes', 'Name', 'col', ('col',)), ('axes', 'Constant', None, ()), ('axes', 'Name', 'col', ('col',)), ('axes', 'Constant', None, ())]
def test_exact_flat_index_root_order(): assert FLAT==[None, 'i', None, None, None, None, None, 'key', 'key', None, 'label', 'c', 'name', 'col', None, None, None, 'col', None, None, None, 'col', None, 'col', None, 'col', None, 'col', None, 'col', None, 'col', None]
def test_exact_index_root_set_and_none_count():
    assert {x for x in FLAT if x}==set(['c', 'col', 'i', 'key', 'label', 'name'])
    assert FLAT.count(None)==19
def test_doc_subscript_anchors_and_values():
    assert re.findall(r"(?i)subscript\w*",DOC)==[]
    assert "pid-compare subscript" not in DOC.lower()
    assert "kp=8" in DOC and "kd=0.55" in DOC and "ki=1.2" in DOC
    assert "1.40" in DOC and "0.03" in DOC
