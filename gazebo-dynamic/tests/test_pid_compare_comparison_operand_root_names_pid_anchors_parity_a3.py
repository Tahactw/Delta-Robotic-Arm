"""1964 pid_compare.py comparison-operator operand root names vs PID.md (static).
AST/text only; target never imported/executed. Row = (operator names,
((operand node type, first Name root or None, all Name roots), ...)) for
Compare left+comparators, Compare nodes in source order.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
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
    assert dict(collections.Counter(r[0] for r in ROWS))=={('Gt',): 1, ('GtE',): 1, ('Eq',): 3}
def test_exact_rows(): assert ROWS==[(('Gt',), (('Call', 'abs', ('abs', 'e')), ('Name', 'band', ('band',)))), (('GtE',), (('Name', 't', ('t',)), ('BinOp', 'T_END', ('T_END',)))), (('Eq',), (('Call', 'float', ('float', 'x')), ('Constant', None, ()))), (('Eq',), (('Call', 'float', ('float', 'x')), ('Constant', None, ()))), (('Eq',), (('Name', '__name__', ('__name__',)), ('Constant', None, ())))]
def test_exact_flat_operand_root_order(): assert FLAT==['abs', 'band', 't', 'T_END', 'float', None, 'float', None, '__name__', None]
def test_exact_operand_root_set_and_none_count():
    assert {x for x in FLAT if x}==set(['T_END', '__name__', 'abs', 'band', 'float', 't'])
    assert FLAT.count(None)==3
def test_doc_comparison_anchors_and_values():
    assert re.findall(r"(?i)compar\w*",DOC)==['comparison', 'comparison', 'compare', 'compare', 'compare', 'compare', 'compare', 'compare', 'compare_repro', 'compared']
    assert "pid-compare comparison" not in DOC.lower()
    assert "kp=8" in DOC and "kd=0.55" in DOC and "ki=1.2" in DOC
    assert "1.40" in DOC and "0.03" in DOC
