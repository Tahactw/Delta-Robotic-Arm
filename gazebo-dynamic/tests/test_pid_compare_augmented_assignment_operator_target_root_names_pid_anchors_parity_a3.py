"""2295 pid_compare.py augmented-assignment operator/target root names vs PID.md (static).
AST/text only; target never imported/executed. Row = (operator type,
target type, target root name); AugAssign nodes in source order.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
def _root(x):
    while isinstance(x,(ast.Attribute,ast.Subscript)): x=x.value
    return x.id if isinstance(x,ast.Name) else None
def _rows():
    rows=[(x.lineno,x.col_offset,(type(x.op).__name__,type(x.target).__name__,_root(x.target))) for x in ast.walk(TREE) if isinstance(x,ast.AugAssign)]
    return [r for _,_,r in sorted(rows)]
ROWS=_rows()
def test_exact_count(): assert len(ROWS)==2
def test_exact_rows(): assert ROWS==[('Add','Name','qd'),('Add','Name','q')]
def test_exact_operator_order(): assert [r[0] for r in ROWS]==['Add','Add']
def test_exact_target_root_set():
    assert {r[2] for r in ROWS if r[2] is not None}=={'q','qd'}
    assert sum(r[2] is None for r in ROWS)==0
def test_doc_augmented_assignment_anchors_and_values():
    assert re.findall(r'(?i)augment\w*',DOC)==[]
    assert re.findall(r'(?i)augassign\w*',DOC)==[]
    assert 'pid-compare augmented-assignment' not in DOC.lower()
    assert 'kp=8' in DOC and 'kd=0.55' in DOC and 'ki=1.2' in DOC and '1.40' in DOC and '0.03' in DOC
    assert 'PD seed 42' in DOC and 'not claimed' in DOC
