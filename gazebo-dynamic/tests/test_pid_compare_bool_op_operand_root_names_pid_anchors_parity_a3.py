"""1933 pid_compare.py boolean-operator operand root names vs PID.md (static).
AST/text only; target never imported/executed. Row = (operator,
((operand node type, first Name root or None, all Name roots), ...)),
BoolOp nodes in source order (nested BoolOps included).
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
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
    assert len(ROWS)==0
    assert dict(collections.Counter(r[0] for r in ROWS))=={}
def test_exact_rows(): assert ROWS==[]
def test_exact_flat_operand_root_order(): assert FLAT==[]
def test_exact_operand_root_set_and_none_count():
    assert {x for x in FLAT if x}==set([])
    assert FLAT.count(None)==0
def test_doc_bool_op_anchors_and_values():
    assert re.findall(r"(?i)bool-?op\w*|boolean\w*",DOC)==[]
    assert "pid-compare bool-op" not in DOC.lower()
    assert "kp=8" in DOC and "kd=0.55" in DOC and "ki=1.2" in DOC
    assert "1.40" in DOC and "0.03" in DOC
