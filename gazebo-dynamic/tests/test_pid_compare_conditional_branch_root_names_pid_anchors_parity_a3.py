"""2055 pid_compare.py conditional-expression branch root names vs PID.md (static).
AST/text only; target never imported/executed. Row = ((node type, first
Name root or None, all Name roots), ...) for IfExp test/body/orelse,
IfExp nodes in source order.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
def _roots(e): return tuple(x.id for x in ast.walk(e) if isinstance(x,ast.Name))
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.IfExp):
            parts=tuple((type(v).__name__,_roots(v)[0] if _roots(v) else None,_roots(v)) for v in (x.test,x.body,x.orelse))
            rows.append((x.lineno,x.col_offset,-x.end_col_offset,parts))
    return [r for _,_,_,r in sorted(rows,key=lambda t:t[:3])]
ROWS=_rows();FLAT=[o[1] for r in ROWS for o in r]
def test_exact_count(): assert len(ROWS)==0
def test_exact_rows(): assert ROWS==[]
def test_exact_flat_branch_root_order(): assert FLAT==[]
def test_exact_branch_root_set_and_none_count():
    assert {x for x in FLAT if x}==set([])
    assert FLAT.count(None)==0
def test_doc_conditional_anchors_and_values():
    assert re.findall(r'(?i)conditional|ifexp|ternary',DOC)==['conditional']
    assert 'conditional-integration' in DOC and 'pid-compare conditional' not in DOC.lower()
    assert 'kp=8' in DOC and 'kd=0.55' in DOC and 'ki=1.2' in DOC
    assert '1.40' in DOC and '0.03' in DOC
    assert 'PD seed 42' in DOC and 'not claimed' in DOC
