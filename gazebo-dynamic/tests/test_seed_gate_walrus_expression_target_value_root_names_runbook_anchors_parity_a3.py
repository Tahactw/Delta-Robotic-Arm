"""2146 seed_gate.py walrus-expression target/value root names vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Row = (target name,
value node type, first value Name root or None, all value Name roots);
NamedExpr nodes in source order.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
def _roots(e): return tuple(x.id for x in ast.walk(e) if isinstance(x,ast.Name))
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.NamedExpr):
            r=_roots(x.value)
            rows.append((x.lineno,x.col_offset,(x.target.id,type(x.value).__name__,r[0] if r else None,r)))
    return [r for _,_,r in sorted(rows)]
ROWS=_rows();TARGETS=[r[0] for r in ROWS];VALUES=[r[2] for r in ROWS]
def test_exact_count(): assert len(ROWS)==0
def test_exact_rows(): assert ROWS==[]
def test_exact_target_order(): assert TARGETS==[]
def test_exact_value_root_set_and_none_count():
    assert {x for x in VALUES if x}==set()
    assert VALUES.count(None)==0
def test_doc_walrus_anchors_and_values():
    assert re.findall(r'(?i)walrus\w*',DOC)==[]
    assert re.findall(r'(?i)named_?expr\w*',DOC)==[]
    assert ':=' not in DOC
    assert 'seed-gate walrus' not in DOC.lower()
    assert '1.40' in DOC and '6/6' in DOC
    assert 'seed_gate' not in DOC
