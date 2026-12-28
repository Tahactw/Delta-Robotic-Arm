"""2027 sweep.py unary-operator operand root names vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Row = (operator name,
((operand node type, first Name root or None, all Name roots),)) for
UnaryOp operand, UnaryOp nodes in source order.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
def _roots(e): return tuple(x.id for x in ast.walk(e) if isinstance(x,ast.Name))
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.UnaryOp):
            v=x.operand;ops=((type(v).__name__,_roots(v)[0] if _roots(v) else None,_roots(v)),)
            rows.append((x.lineno,x.col_offset,-x.end_col_offset,(type(x.op).__name__,ops)))
    return [r for _,_,_,r in sorted(rows,key=lambda t:t[:3])]
ROWS=_rows();FLAT=[o[1] for r in ROWS for o in r[1]]
def test_exact_count_and_operators():
    assert len(ROWS)==4
    assert dict(collections.Counter(r[0] for r in ROWS))=={'Not': 2, 'USub': 2}
def test_exact_rows(): assert ROWS==[('Not', (('Subscript', 'row', ('row',)),)), ('USub', (('BinOp', 'n_colors', ('n_colors', 'cubes')),)), ('USub', (('Name', 'cubes', ('cubes',)),)), ('Not', (('Name', 'force', ('force',)),))]
def test_exact_flat_operand_root_order(): assert FLAT==['row', 'n_colors', 'cubes', 'force']
def test_exact_operand_root_set_and_none_count():
    assert {x for x in FLAT if x}==set(['cubes', 'force', 'n_colors', 'row'])
    assert FLAT.count(None)==0
def test_doc_unary_anchors_and_values():
    assert re.findall(r"(?i)unary|operator",DOC)==[]
    assert "sweep unary" not in DOC.lower()
    assert "12/12" in DOC and "10.36" in DOC and "0.79" in DOC
    assert "13.0" in DOC and "withdrawn" in DOC
