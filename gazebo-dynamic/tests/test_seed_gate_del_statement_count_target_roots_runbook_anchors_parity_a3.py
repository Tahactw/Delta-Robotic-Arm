"""2387 seed_gate.py del-statement count/target roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Count/roots are AST Delete
nodes and their target root names; documented set is exact del-statement anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
def _root(x):
    while isinstance(x,(ast.Attribute,ast.Subscript)): x=x.value
    return x.id if isinstance(x,ast.Name) else None
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.Delete)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,type(t).__name__,_root(t)) for x in NODES for t in x.targets]
def test_exact_delete_count(): assert len(NODES)==0
def test_exact_delete_rows(): assert ROWS==[]
def test_exact_target_root_set(): assert {r[2] for r in ROWS if r[2]}==set()
def test_no_del_statement_phrase_in_source(): assert 'del-statement' not in SRC.lower()
def test_doc_del_statement_anchors_and_values():
    assert re.findall(r'(?i)del[- ]statement',DOC)==[]
    assert 'seed-gate del-statement' not in DOC.lower()
    assert re.findall(r'(?i)\bdel\b',DOC)==[]
    assert re.findall(r'(?i)\bdelete\w*',DOC)==[]
    assert '1.40 N·m' in DOC and '6/6 verified' in DOC and 'seed_gate' not in DOC
