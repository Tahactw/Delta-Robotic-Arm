"""2177 sweep.py yield-expression value root names vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Row = (node type,
value node type or None, first value Name root or None, all value
Name roots); Yield/YieldFrom nodes in source order.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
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
    assert re.findall(r'(?i)generator\w*',DOC)==['generator','generator']
    assert 'sweep yield' not in DOC.lower()
    assert '12/12' in DOC and '10.36' in DOC and '0.79' in DOC and '13.0' in DOC
