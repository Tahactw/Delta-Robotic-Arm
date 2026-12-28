"""2717 seed_gate.py list-literal count/element-count roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Count/roots are AST
List nodes and their element counts; documented set is exact
seed-gate list-literal anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.List)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,len(x.elts),type(x.ctx).__name__,tuple(type(e).__name__ for e in x.elts)) for x in NODES]
ELTS=[r[1] for r in ROWS]
def test_exact_list_literal_count(): assert len(NODES)==13
def test_exact_list_literal_rows(): assert ROWS==[(149, 0, 'Load', ()), (154, 0, 'Load', ()), (193, 4, 'Load', ('Tuple', 'Tuple', 'Tuple', 'Tuple')), (217, 1, 'Load', ('JoinedStr',)), (264, 1, 'Load', ('Constant',)), (274, 0, 'Load', ()), (288, 1, 'Load', ('Constant',)), (290, 1, 'Load', ('Call',)), (323, 3, 'Load', ('Call', 'Constant', 'Constant')), (325, 3, 'Load', ('Call', 'Constant', 'Constant')), (326, 3, 'Load', ('Call', 'Constant', 'Constant')), (327, 3, 'Load', ('Call', 'Constant', 'Constant')), (334, 0, 'Load', ())]
def test_exact_list_element_count_list(): assert ELTS==[0, 0, 4, 1, 1, 0, 1, 1, 3, 3, 3, 3, 0] and sorted(ELTS)==[0, 0, 0, 0, 1, 1, 1, 1, 3, 3, 3, 3, 4]
def test_exact_list_counts_by_ctx_and_elements():
    assert {c:sum(1 for r in ROWS if r[2]==c) for c in {r[2] for r in ROWS}}=={ 'Load': 13 }
    assert {e:ELTS.count(e) for e in set(ELTS)}=={ 0: 4, 1: 4, 3: 4, 4: 1 }
def test_doc_list_literal_anchors_and_values():
    assert re.findall(r'(?i)list[- ]literal',DOC)==[]
    assert re.findall(r'(?i)list',DOC)==[]
    assert 'seed-gate list-literal' not in DOC.lower()
    assert 'seed_gate' not in DOC
    assert DOC.count('6/6')==3
