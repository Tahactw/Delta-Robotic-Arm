"""2236 seed_gate.py return value root names vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Row = (value node type,
first value Name root or None, all value Name roots); Return nodes in
source order.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.Return):
            if x.value is None: rows.append((x.lineno,x.col_offset,("None",None,())))
            else:
                r=tuple(v.id for v in ast.walk(x.value) if isinstance(v,ast.Name))
                rows.append((x.lineno,x.col_offset,(type(x.value).__name__,r[0] if r else None,r)))
    return [r for _,_,r in sorted(rows)]
ROWS=_rows();VALUES=[r[1] for r in ROWS]
def test_exact_count(): assert len(ROWS)==19
def test_exact_rows(): assert ROWS==[('UnaryOp', 'self', ('self',)), ('Name', 'value', ('value',)), ('Tuple', 'cubes', ('cubes', 'sorted_cubes', 'verified')), ('Name', 'value', ('value',)), ('Tuple', 'rows', ('rows', 'saturated_rows', 'rows', 'max', 'closure', 'rows', 'sum', 'closure', 'saturated_rows')), ('Name', 'result', ('result',)), ('ListComp', 'evaluate_seed', ('evaluate_seed', 'results_dir', 'seed', 'thresholds', 'seed', 'seeds')), ('Call', 'lines', ('lines',)), ('Tuple', 'str', ('str', 'exc')), ('Tuple', 'results', ('results', 'results')), ('IfExp', 'failures', ('failures',)), ('Name', 'seeds', ('seeds',)), ('Name', 'parser', ('parser',)), ('Call', 'run_self_test', ('run_self_test',)), ('Constant', None, ()), ('Constant', None, ()), ('Constant', None, ()), ('Constant', None, ()), ('IfExp', 'all', ('all', 'r', 'r', 'results'))]
def test_exact_value_type_order(): assert [r[0] for r in ROWS]==['UnaryOp', 'Name', 'Tuple', 'Name', 'Tuple', 'Name', 'ListComp', 'Call', 'Tuple', 'Tuple', 'IfExp', 'Name', 'Name', 'Call', 'Constant', 'Constant', 'Constant', 'Constant', 'IfExp']
def test_exact_value_root_set_and_none_count():
    assert {x for x in VALUES if x}=={'self', 'seeds', 'cubes', 'run_self_test', 'parser', 'result', 'lines', 'failures', 'all', 'rows', 'value', 'evaluate_seed', 'results', 'str'}
    assert VALUES.count(None)==4
def test_doc_return_anchors_and_values():
    assert re.findall(r'(?i)return\w*',DOC)==[]
    assert 'seed-gate return' not in DOC.lower()
    assert '1.40' in DOC and '6/6' in DOC and 'seed_gate' not in DOC
