"""2267 sweep.py global/nonlocal statement names vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Row = (statement type,
tuple of declared names); Global/Nonlocal nodes in source order.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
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
    assert 'sweep global-nonlocal' not in DOC.lower()
    assert '12/12' in DOC and '10.36' in DOC and '0.79%' in DOC and '13.0' in DOC
