"""2297 sweep.py augmented-assignment operator/target root names vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Row = (operator type,
target type, target root name); AugAssign nodes in source order.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
def _root(x):
    while isinstance(x,(ast.Attribute,ast.Subscript)): x=x.value
    return x.id if isinstance(x,ast.Name) else None
def _rows():
    rows=[(x.lineno,x.col_offset,(type(x.op).__name__,type(x.target).__name__,_root(x.target))) for x in ast.walk(TREE) if isinstance(x,ast.AugAssign)]
    return [r for _,_,r in sorted(rows)]
ROWS=_rows()
def test_exact_count(): assert len(ROWS)==0
def test_exact_rows(): assert ROWS==[]
def test_exact_operator_order(): assert [r[0] for r in ROWS]==[]
def test_exact_target_root_set():
    assert {r[2] for r in ROWS if r[2] is not None}==set()
    assert sum(r[2] is None for r in ROWS)==0
def test_doc_augmented_assignment_anchors_and_values():
    assert re.findall(r'(?i)augment\w*',DOC)==[]
    assert re.findall(r'(?i)augassign\w*',DOC)==[]
    assert 'sweep augmented-assignment' not in DOC.lower()
    assert '12/12' in DOC and '10.36' in DOC and '0.79%' in DOC and '13.0' in DOC
