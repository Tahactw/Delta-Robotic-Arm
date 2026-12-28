"""2265 pid_compare.py global/nonlocal statement names vs PID.md (static).
AST/text only; target never imported/executed. Row = (statement type,
tuple of declared names); Global/Nonlocal nodes in source order.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
def _rows():
    rows=[(x.lineno,x.col_offset,(type(x).__name__,tuple(x.names))) for x in ast.walk(TREE) if isinstance(x,(ast.Global,ast.Nonlocal))]
    return [r for _,_,r in sorted(rows)]
ROWS=_rows();GLOBAL=[name for kind,names in ROWS if kind=="Global" for name in names];NONLOCAL=[name for kind,names in ROWS if kind=="Nonlocal" for name in names]
def test_exact_count(): assert len(ROWS)==0
def test_exact_rows(): assert ROWS==[]
def test_exact_statement_type_order(): assert [r[0] for r in ROWS]==[]
def test_exact_global_and_nonlocal_name_sets():
    assert GLOBAL==[] and NONLOCAL==[]
    assert set(GLOBAL)==set() and set(NONLOCAL)==set()
def test_doc_global_nonlocal_anchors_and_values():
    assert re.findall(r'(?i)global\w*',DOC)==[]
    assert re.findall(r'(?i)nonlocal\w*',DOC)==[]
    assert 'pid-compare global-nonlocal' not in DOC.lower()
    assert 'kp=8' in DOC and 'kd=0.55' in DOC and 'ki=1.2' in DOC and '1.40' in DOC and '0.03' in DOC
    assert 'PD seed 42' in DOC and 'not claimed' in DOC
