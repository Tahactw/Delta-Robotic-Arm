"""2117 sweep.py starred-expression operand root names vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Row = (value node type,
first Name root or None, all Name roots, ctx type); Starred nodes in
source order. *args/**kwargs parameters are not Starred nodes.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
def _roots(e): return tuple(x.id for x in ast.walk(e) if isinstance(x,ast.Name))
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.Starred):
            r=_roots(x.value)
            rows.append((x.lineno,x.col_offset,-x.end_col_offset,(type(x.value).__name__,r[0] if r else None,r,type(x.ctx).__name__)))
    return [r for _,_,_,r in sorted(rows,key=lambda t:t[:3])]
ROWS=_rows();FLAT=[r[1] for r in ROWS]
def test_exact_count(): assert len(ROWS)==0
def test_exact_rows(): assert ROWS==[]
def test_exact_flat_operand_root_order(): assert FLAT==[]
def test_exact_operand_root_set_and_none_count():
    assert {x for x in FLAT if x}==set()
    assert FLAT.count(None)==0
def test_doc_starred_anchors_and_values():
    assert re.findall(r'(?i)starred\w*',DOC)==[]
    assert re.findall(r'(?i)star\w*',DOC)==[]
    assert 'sweep starred' not in DOC.lower()
    assert '12/12' in DOC and '10.36' in DOC and '0.79' in DOC and '13.0' in DOC
