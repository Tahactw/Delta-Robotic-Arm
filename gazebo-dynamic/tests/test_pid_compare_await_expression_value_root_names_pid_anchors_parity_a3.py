"""2205 pid_compare.py await-expression value root names vs PID.md (static).
AST/text only; target never imported/executed. Row = (value node type,
first value Name root or None, all value Name roots); Await nodes in
source order.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.Await):
            r=tuple(n.id for n in ast.walk(x.value) if isinstance(n,ast.Name))
            rows.append((x.lineno,x.col_offset,(type(x.value).__name__,r[0] if r else None,r)))
    return [r for _,_,r in sorted(rows)]
ROWS=_rows();VALUES=[r[1] for r in ROWS]
def test_exact_count(): assert len(ROWS)==0
def test_exact_rows(): assert ROWS==[]
def test_exact_value_type_order(): assert [r[0] for r in ROWS]==[]
def test_exact_value_root_set_and_none_count():
    assert {x for x in VALUES if x}==set()
    assert VALUES.count(None)==0
def test_doc_await_anchors_and_values():
    assert re.findall(r'(?i)await\w*',DOC)==[]
    assert re.findall(r'(?i)async\w*',DOC)==[]
    assert re.findall(r'(?i)coroutine\w*',DOC)==[]
    assert 'pid-compare await' not in DOC.lower()
    assert 'kp=8' in DOC and 'kd=0.55' in DOC and 'ki=1.2' in DOC and '1.40' in DOC and '0.03' in DOC
    assert 'PD seed 42' in DOC and 'not claimed' in DOC
