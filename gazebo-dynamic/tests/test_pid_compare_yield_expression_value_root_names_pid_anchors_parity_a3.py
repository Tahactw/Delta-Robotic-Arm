"""2175 pid_compare.py yield-expression value root names vs PID.md (static).
AST/text only; target never imported/executed. Row = (node type,
value node type or None, first value Name root or None, all value
Name roots); Yield/YieldFrom nodes in source order.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,(ast.Yield,ast.YieldFrom)):
            r=tuple(n.id for n in ast.walk(x.value) if isinstance(n,ast.Name)) if x.value else ()
            rows.append((x.lineno,x.col_offset,(type(x).__name__,type(x.value).__name__ if x.value else None,r[0] if r else None,r)))
    return [r for _,_,r in sorted(rows)]
ROWS=_rows();VALUES=[r[2] for r in ROWS]
def test_exact_count(): assert len(ROWS)==0
def test_exact_rows(): assert ROWS==[]
def test_exact_node_type_order(): assert [r[0] for r in ROWS]==[]
def test_exact_value_root_set_and_none_count():
    assert {x for x in VALUES if x}==set()
    assert VALUES.count(None)==0
def test_doc_yield_anchors_and_values():
    assert re.findall(r'(?i)yield\w*',DOC)==[]
    assert re.findall(r'(?i)generator\w*',DOC)==[]
    assert 'pid-compare yield' not in DOC.lower()
    assert 'kp=8' in DOC and 'kd=0.55' in DOC and 'ki=1.2' in DOC and '1.40' in DOC and '0.03' in DOC
    assert 'PD seed 42' in DOC and 'not claimed' in DOC
