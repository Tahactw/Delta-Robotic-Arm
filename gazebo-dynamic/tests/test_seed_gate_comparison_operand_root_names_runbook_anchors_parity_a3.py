"""1965 seed_gate.py comparison-operator operand root names vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Row = (operator names,
((operand node type, first Name root or None, all Name roots), ...)) for
Compare left+comparators, Compare nodes in source order.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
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
    assert len(ROWS)==37
    assert dict(collections.Counter(r[0] for r in ROWS))=={('IsNot',): 3, ('NotEq',): 1, ('LtE',): 1, ('LtE', 'LtE'): 1, ('NotIn',): 2, ('GtE',): 1, ('Lt',): 2, ('Eq',): 19, ('Gt',): 3, ('In',): 4}
def test_exact_rows(): assert ROWS==[(('IsNot',), (('Name', 'file_seed', ('file_seed',)), ('Constant', None, ()))), (('NotEq',), (('Name', 'file_seed', ('file_seed',)), ('Name', 'seed', ('seed',)))), (('LtE',), (('Name', 'cubes', ('cubes',)), ('Constant', None, ()))), (('LtE', 'LtE'), (('Constant', None, ()), ('Name', 'value', ('value',)), ('Name', 'cubes', ('cubes',)))), (('NotIn',), (('Constant', None, ()), ('Name', 'fieldnames', ('fieldnames',)))), (('GtE',), (('Call', 'abs', ('abs', 'tau')), ('BinOp', 'cap', ('cap',)))), (('Lt',), (('Name', 'value', ('value',)), ('Name', 'limit', ('limit',)))), (('Eq',), (('Name', 'operator', ('operator',)), ('Constant', None, ()))), (('Gt',), (('Name', 'value', ('value',)), ('Name', 'limit', ('limit',)))), (('IsNot',), (('Name', 'result_text', ('result_text',)), ('Constant', None, ()))), (('Eq',), (('Name', 'status', ('status',)), ('Constant', None, ()))), (('Eq',), (('Name', 'status', ('status',)), ('Constant', None, ()))), (('In',), (('Constant', None, ()), ('Name', 'm', ('m',)))), (('Eq',), (('Name', 'status', ('status',)), ('Constant', None, ()))), (('In',), (('Constant', None, ()), ('Name', 'm', ('m',)))), (('Eq',), (('Name', 'status', ('status',)), ('Constant', None, ()))), (('In',), (('Constant', None, ()), ('Name', 'm', ('m',)))), (('Eq',), (('Name', 'status', ('status',)), ('Constant', None, ()))), (('In',), (('Constant', None, ()), ('Name', 'm', ('m',)))), (('Eq',), (('Name', 'status', ('status',)), ('Constant', None, ()))), (('Eq',), (('Name', 'status', ('status',)), ('Constant', None, ()))), (('Eq',), (('Name', 'status', ('status',)), ('Constant', None, ()))), (('Eq',), (('Name', 'status', ('status',)), ('Constant', None, ()))), (('Eq',), (('Name', 'status', ('status',)), ('Constant', None, ()))), (('Eq',), (('Name', 'status', ('status',)), ('Constant', None, ()))), (('Eq',), (('Name', 'status', ('status',)), ('Constant', None, ()))), (('Eq',), (('Call', 'main', ('main', 'str', 'directory')), ('Constant', None, ()))), (('Eq',), (('Call', 'main', ('main', 'str', 'directory')), ('Constant', None, ()))), (('Eq',), (('Call', 'main', ('main', 'str', 'directory')), ('Constant', None, ()))), (('Eq',), (('Call', 'main', ('main', 'str', 'directory')), ('Constant', None, ()))), (('NotIn',), (('Name', 'seed', ('seed',)), ('Name', 'seeds', ('seeds',)))), (('IsNot',), (('Name', 'argv', ('argv',)), ('Constant', None, ()))), (('Lt',), (('Name', 'value', ('value',)), ('Constant', None, ()))), (('Eq',), (('Attribute', 'thresholds', ('thresholds',)), ('Constant', None, ()))), (('Gt',), (('Attribute', 'thresholds', ('thresholds',)), ('Constant', None, ()))), (('Gt',), (('Attribute', 'thresholds', ('thresholds',)), ('Constant', None, ()))), (('Eq',), (('Name', '__name__', ('__name__',)), ('Constant', None, ())))]
def test_exact_flat_operand_root_order(): assert FLAT==['file_seed', None, 'file_seed', 'seed', 'cubes', None, None, 'value', 'cubes', None, 'fieldnames', 'abs', 'cap', 'value', 'limit', 'operator', None, 'value', 'limit', 'result_text', None, 'status', None, 'status', None, None, 'm', 'status', None, None, 'm', 'status', None, None, 'm', 'status', None, None, 'm', 'status', None, 'status', None, 'status', None, 'status', None, 'status', None, 'status', None, 'status', None, 'main', None, 'main', None, 'main', None, 'main', None, 'seed', 'seeds', 'argv', None, 'value', None, 'thresholds', None, 'thresholds', None, 'thresholds', None, '__name__', None]
def test_exact_operand_root_set_and_none_count():
    assert {x for x in FLAT if x}==set(['__name__', 'abs', 'argv', 'cap', 'cubes', 'fieldnames', 'file_seed', 'limit', 'm', 'main', 'operator', 'result_text', 'seed', 'seeds', 'status', 'thresholds', 'value'])
    assert FLAT.count(None)==32
def test_doc_comparison_anchors_and_values():
    assert re.findall(r"(?i)compar\w*",DOC)==[]
    assert "seed-gate comparison" not in DOC.lower()
    assert "seed_gate" not in DOC
    assert "1.40" in DOC and "6/6" in DOC
