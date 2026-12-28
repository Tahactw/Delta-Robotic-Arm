"""1996 sweep.py binary-operator operand root names vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Row = (operator name,
((operand node type, first Name root or None, all Name roots), ...)) for
BinOp left/right, BinOp nodes in source order.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
def _roots(e): return tuple(x.id for x in ast.walk(e) if isinstance(x,ast.Name))
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.BinOp):
            ops=tuple((type(v).__name__,_roots(v)[0] if _roots(v) else None,_roots(v)) for v in (x.left,x.right))
            rows.append((x.lineno,x.col_offset,-x.end_col_offset,(type(x.op).__name__,ops)))
    return [r for _,_,_,r in sorted(rows,key=lambda t:t[:3])]
ROWS=_rows();FLAT=[o[1] for r in ROWS for o in r[1]]
def test_exact_count_and_operators():
    assert len(ROWS)==4
    assert dict(collections.Counter(r[0] for r in ROWS))=={'FloorDiv': 1, 'Mult': 1, 'Sub': 2}
def test_exact_rows(): assert ROWS==[('FloorDiv', (('UnaryOp', 'cubes', ('cubes',)), ('Name', 'n_colors', ('n_colors',)))), ('Mult', (('Name', 'belt', ('belt',)), ('Constant', None, ()))), ('Sub', (('Call', 'time', ('time',)), ('Name', 'start', ('start',)))), ('Sub', (('Call', 'time', ('time',)), ('Name', 'start', ('start',))))]
def test_exact_flat_operand_root_order(): assert FLAT==['cubes', 'n_colors', 'belt', None, 'time', 'start', 'time', 'start']
def test_exact_operand_root_set_and_none_count():
    assert {x for x in FLAT if x}==set(['belt', 'cubes', 'n_colors', 'start', 'time'])
    assert FLAT.count(None)==1
def test_doc_binop_anchors_and_values():
    assert re.findall(r"(?i)binop|binary|operator",DOC)==[]
    assert "sweep binop" not in DOC.lower()
    assert "12/12" in DOC and "10.36" in DOC and "0.79%" in DOC
    assert "13.0 cubes/min claim are withdrawn" in DOC
