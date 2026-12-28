"""1966 sweep.py comparison-operator operand root names vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Row = (operator names,
((operand node type, first Name root or None, all Name roots), ...)) for
Compare left+comparators, Compare nodes in source order.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
def _roots(e): return tuple(x.id for x in ast.walk(e) if isinstance(x,ast.Name))
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.Compare):
            ops=tuple((type(v).__name__,_roots(v)[0] if _roots(v) else None,_roots(v)) for v in (x.left,)+tuple(x.comparators))
            rows.append((x.lineno,x.col_offset,-x.end_col_offset,(tuple(type(o).__name__ for o in x.ops),ops)))
    return [r for _,_,_,r in sorted(rows,key=lambda t:t[:3])]
ROWS=_rows();FLAT=[o[1] for r in ROWS for o in r[1]]
def test_exact_count_and_operators():
    assert len(ROWS)==5
    assert dict(collections.Counter(r[0] for r in ROWS))=={('Gt',): 1, ('Eq',): 3, ('Is',): 1}
def test_exact_rows(): assert ROWS==[(('Gt',), (('Name', 'per_color', ('per_color',)), ('Attribute', 'sc_mod', ('sc_mod',)))), (('Eq',), (('Subscript', 'r', ('r',)), ('Constant', None, ()))), (('Eq',), (('Attribute', 'args', ('args',)), ('Attribute', 'args', ('args',)))), (('Is',), (('Attribute', 'args', ('args',)), ('Constant', None, ()))), (('Eq',), (('Name', '__name__', ('__name__',)), ('Constant', None, ())))]
def test_exact_flat_operand_root_order(): assert FLAT==['per_color', 'sc_mod', 'r', None, 'args', 'args', 'args', None, '__name__', None]
def test_exact_operand_root_set_and_none_count():
    assert {x for x in FLAT if x}==set(['__name__', 'args', 'per_color', 'r', 'sc_mod'])
    assert FLAT.count(None)==3
def test_doc_comparison_anchors_and_values():
    assert re.findall(r"(?i)compar\w*",DOC)==[]
    assert "sweep comparison" not in DOC.lower()
    assert "MEASURED-VERIFIED 12/12" in DOC and "cycle 10.36 s/cube" in DOC and "saturation 0.79%" in DOC
    assert "13.0 cubes/min claim are withdrawn" in DOC
