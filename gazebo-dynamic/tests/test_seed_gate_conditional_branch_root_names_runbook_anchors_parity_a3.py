"""2056 seed_gate.py conditional-expression branch root names vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Row = ((node type, first
Name root or None, all Name roots), ...) for IfExp test/body/orelse,
IfExp nodes in source order.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
def _roots(e): return tuple(x.id for x in ast.walk(e) if isinstance(x,ast.Name))
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.IfExp):
            parts=tuple((type(v).__name__,_roots(v)[0] if _roots(v) else None,_roots(v)) for v in (x.test,x.body,x.orelse))
            rows.append((x.lineno,x.col_offset,-x.end_col_offset,parts))
    return [r for _,_,_,r in sorted(rows,key=lambda t:t[:3])]
ROWS=_rows();FLAT=[o[1] for r in ROWS for o in r]
def test_exact_count(): assert len(ROWS)==12
def test_exact_rows(): assert ROWS==[(('Compare', 'operator', ('operator',)), ('Compare', 'value', ('value', 'limit')), ('Compare', 'value', ('value', 'limit'))), (('Attribute', 'r', ('r',)), ('Constant', None, ()), ('Constant', None, ())), (('Name', 'overall', ('overall',)), ('Constant', None, ()), ('Constant', None, ())), (('Compare', 'result_text', ('result_text',)), ('Name', 'result_text', ('result_text',)), ('Call', 'json', ('json', 'seed', 'cubes', 'sorted_cubes', 'verified'))), (('Name', 'condition', ('condition',)), ('Constant', None, ()), ('Constant', None, ())), (('BoolOp', 'detail', ('detail', 'condition')), ('JoinedStr', 'detail', ('detail',)), ('Constant', None, ())), (('Attribute', 'results', ('results',)), ('Constant', None, ()), ('Constant', None, ())), (('Name', 'failures', ('failures',)), ('BinOp', 'failures', ('failures',)), ('Constant', None, ())), (('Name', 'failures', ('failures',)), ('Constant', None, ()), ('Constant', None, ())), (('Compare', 'argv', ('argv',)), ('Call', 'list', ('list', 'argv')), ('Constant', None, ())), (('Attribute', 'args', ('args',)), ('Call', 'Path', ('Path', 'args')), ('BinOp', 'Path', ('Path', '__file__'))), (('Call', 'all', ('all', 'r', 'r', 'results')), ('Constant', None, ()), ('Constant', None, ()))]
def test_exact_flat_branch_root_order(): assert FLAT==['operator', 'value', 'value', 'r', None, None, 'overall', None, None, 'result_text', 'result_text', 'json', 'condition', None, None, 'detail', 'detail', None, 'results', None, None, 'failures', 'failures', None, 'failures', None, None, 'argv', 'list', None, 'args', 'Path', 'Path', 'all', None, None]
def test_exact_branch_root_set_and_none_count():
    assert {x for x in FLAT if x}==set(['Path', 'all', 'args', 'argv', 'condition', 'detail', 'failures', 'json', 'list', 'operator', 'overall', 'r', 'result_text', 'results', 'value'])
    assert FLAT.count(None)==15
def test_doc_conditional_anchors_and_values():
    assert re.findall(r'(?i)conditional|ifexp|ternary',DOC)==[]
    assert 'seed-gate conditional' not in DOC.lower() and 'seed_gate' not in DOC
    assert '1.40' in DOC and '6/6' in DOC
