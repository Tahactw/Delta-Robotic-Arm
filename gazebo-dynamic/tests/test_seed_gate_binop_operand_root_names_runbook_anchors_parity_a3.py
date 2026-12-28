"""1995 seed_gate.py binary-operator operand root names vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Row = (operator name,
((operand node type, first Name root or None, all Name roots), ...)) for
BinOp left/right, BinOp nodes in source order.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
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
    assert len(ROWS)==17
    assert dict(collections.Counter(r[0] for r in ROWS))=={'Div': 8, 'Mult': 4, 'Sub': 1, 'Add': 3, 'BitOr': 1}
def test_exact_rows(): assert ROWS==[('Div', (('Name', 'results_dir', ('results_dir',)), ('JoinedStr', 'seed', ('seed',)))), ('Div', (('Name', 'results_dir', ('results_dir',)), ('JoinedStr', 'seed', ('seed',)))), ('Mult', (('Name', 'cap', ('cap',)), ('BinOp', None, ()))), ('Sub', (('Constant', None, ()), ('Constant', None, ()))), ('Div', (('Call', 'sum', ('sum', 'closure')), ('Name', 'rows', ('rows',)))), ('Div', (('BinOp', 'saturated_rows', ('saturated_rows',)), ('Name', 'rows', ('rows',)))), ('Mult', (('Constant', None, ()), ('Name', 'saturated_rows', ('saturated_rows',)))), ('Div', (('BinOp', 'verified', ('verified',)), ('Name', 'cubes', ('cubes',)))), ('Mult', (('Constant', None, ()), ('Name', 'verified', ('verified',)))), ('Div', (('Name', 'directory', ('directory',)), ('JoinedStr', 'seed', ('seed',)))), ('Mult', (('Name', 'i', ('i',)), ('Constant', None, ()))), ('Div', (('Name', 'directory', ('directory',)), ('JoinedStr', 'seed', ('seed',)))), ('Add', (('Call', 'lines', ('lines',)), ('Constant', None, ()))), ('Add', (('JoinedStr', 'name', ('name', 'condition')), ('IfExp', 'detail', ('detail', 'condition', 'detail')))), ('Add', (('Constant', None, ()), ('Call', 'failures', ('failures',)))), ('Div', (('Attribute', 'Path', ('Path', '__file__')), ('Constant', None, ()))), ('BitOr', (('Call', 'asdict', ('asdict', 'r')), ('Dict', 'r', ('r',))))]
def test_exact_flat_operand_root_order(): assert FLAT==['results_dir', 'seed', 'results_dir', 'seed', 'cap', None, None, None, 'sum', 'rows', 'saturated_rows', 'rows', None, 'saturated_rows', 'verified', 'cubes', None, 'verified', 'directory', 'seed', 'i', None, 'directory', 'seed', 'lines', None, 'name', 'detail', None, 'failures', 'Path', None, 'asdict', 'r']
def test_exact_operand_root_set_and_none_count():
    assert {x for x in FLAT if x}==set(['Path', 'asdict', 'cap', 'cubes', 'detail', 'directory', 'failures', 'i', 'lines', 'name', 'r', 'results_dir', 'rows', 'saturated_rows', 'seed', 'sum', 'verified'])
    assert FLAT.count(None)==9
def test_doc_binop_anchors_and_values():
    assert re.findall(r"(?i)binop|binary|operator",DOC)==[]
    assert "seed-gate binop" not in DOC.lower()
    assert "seed_gate" not in DOC
    assert "1.40" in DOC and "6/6" in DOC
