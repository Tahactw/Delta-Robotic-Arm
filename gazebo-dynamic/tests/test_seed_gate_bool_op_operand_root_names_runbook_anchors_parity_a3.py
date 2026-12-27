"""1934 seed_gate.py boolean-operator operand root names vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Row = (operator,
((operand node type, first Name root or None, all Name roots), ...)),
BoolOp nodes in source order (nested BoolOps included).
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
def _roots(e): return tuple(x.id for x in ast.walk(e) if isinstance(x,ast.Name))
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.BoolOp):
            ops=tuple((type(v).__name__,_roots(v)[0] if _roots(v) else None,_roots(v)) for v in x.values)
            rows.append((x.lineno,x.col_offset,-x.end_col_offset,(type(x.op).__name__,ops)))
    return [r for _,_,_,r in sorted(rows,key=lambda t:t[:3])]
ROWS=_rows();FLAT=[o[1] for r in ROWS for o in r[1]]
def test_exact_count_and_operators():
    assert len(ROWS)==10
    assert dict(collections.Counter(r[0] for r in ROWS))=={'Or': 4, 'And': 6}
def test_exact_rows(): assert ROWS==[('Or', (('Call', 'isinstance', ('isinstance', 'value', 'bool')), ('UnaryOp', 'isinstance', ('isinstance', 'value', 'int')))), ('And', (('Compare', 'file_seed', ('file_seed',)), ('Compare', 'file_seed', ('file_seed', 'seed')))), ('Or', (('Attribute', 'reader', ('reader',)), ('List', None, ()))), ('And', (('Name', 'detail', ('detail',)), ('UnaryOp', 'condition', ('condition',)))), ('And', (('Compare', 'status', ('status',)), ('Call', 'any', ('any', 'm', 'm', 'msgs')))), ('And', (('Compare', 'status', ('status',)), ('Call', 'any', ('any', 'm', 'm', 'msgs')))), ('And', (('Compare', 'status', ('status',)), ('Call', 'any', ('any', 'm', 'm', 'msgs')))), ('And', (('Compare', 'status', ('status',)), ('Call', 'any', ('any', 'm', 'm', 'msgs')))), ('Or', (('UnaryOp', 'value', ('value', 'math')), ('Compare', 'value', ('value',)))), ('Or', (('Compare', 'thresholds', ('thresholds',)), ('Compare', 'thresholds', ('thresholds',))))]
def test_exact_flat_operand_root_order(): assert FLAT==['isinstance', 'isinstance', 'file_seed', 'file_seed', 'reader', None, 'detail', 'condition', 'status', 'any', 'status', 'any', 'status', 'any', 'status', 'any', 'value', 'value', 'thresholds', 'thresholds']
def test_exact_operand_root_set_and_none_count():
    assert {x for x in FLAT if x}==set(['any', 'condition', 'detail', 'file_seed', 'isinstance', 'reader', 'status', 'thresholds', 'value'])
    assert FLAT.count(None)==1
def test_doc_bool_op_anchors_and_values():
    assert re.findall(r"(?i)bool-?op\w*|boolean\w*",DOC)==[]
    assert "seed-gate bool-op" not in DOC.lower()
    assert "seed_gate" not in DOC
    assert "1.40" in DOC and "6/6" in DOC
