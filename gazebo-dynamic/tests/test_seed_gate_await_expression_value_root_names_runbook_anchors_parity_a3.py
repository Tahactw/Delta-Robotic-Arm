"""2206 seed_gate.py await-expression value root names vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Row = (value node type,
first value Name root or None, all value Name roots); Await nodes in
source order.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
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
    assert 'seed-gate await' not in DOC.lower()
    assert '1.40' in DOC and '6/6' in DOC and 'seed_gate' not in DOC
