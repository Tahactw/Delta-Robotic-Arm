"""2026 seed_gate.py unary-operator operand root names vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Row = (operator name,
((operand node type, first Name root or None, all Name roots),)) for
UnaryOp operand, UnaryOp nodes in source order.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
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
    assert len(ROWS)==16
    assert dict(collections.Counter(r[0] for r in ROWS))=={'Not': 16}
def test_exact_rows(): assert ROWS==[('Not', (('Attribute', 'self', ('self',)),)), ('Not', (('Call', 'isinstance', ('isinstance', 'value', 'int')),)), ('Not', (('Call', 'path', ('path',)),)), ('Not', (('Call', 'isinstance', ('isinstance', 'data', 'dict')),)), ('Not', (('Compare', 'value', ('value', 'cubes')),)), ('Not', (('Call', 'value', ('value', 'math')),)), ('Not', (('Call', 'path', ('path',)),)), ('Not', (('Name', 'torque_columns', ('torque_columns',)),)), ('Not', (('Name', 'closure', ('closure',)),)), ('Not', (('Call', 'results_dir', ('results_dir',)),)), ('Not', (('Name', 'seeds', ('seeds',)),)), ('Not', (('Name', 'condition', ('condition',)),)), ('Not', (('Name', 'condition', ('condition',)),)), ('Not', (('Name', 'part', ('part',)),)), ('Not', (('Name', 'seeds', ('seeds',)),)), ('Not', (('Call', 'value', ('value', 'math')),))]
def test_exact_flat_operand_root_order(): assert FLAT==['self', 'isinstance', 'path', 'isinstance', 'value', 'value', 'path', 'torque_columns', 'closure', 'results_dir', 'seeds', 'condition', 'condition', 'part', 'seeds', 'value']
def test_exact_operand_root_set_and_none_count():
    assert {x for x in FLAT if x}==set(['closure', 'condition', 'isinstance', 'part', 'path', 'results_dir', 'seeds', 'self', 'torque_columns', 'value'])
    assert FLAT.count(None)==0
def test_doc_unary_anchors_and_values():
    assert re.findall(r"(?i)unary|operator",DOC)==[]
    assert "seed-gate unary" not in DOC.lower()
    assert "1.40" in DOC and "6/6" in DOC
    assert "seed_gate" not in DOC
