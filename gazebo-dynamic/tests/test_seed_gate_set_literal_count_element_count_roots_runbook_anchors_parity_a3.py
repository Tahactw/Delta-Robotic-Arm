"""2777 seed_gate.py set-literal count/element-count roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Count/roots are AST
Set nodes and their element counts; documented set is exact
seed-gate set-literal anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.Set)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,len(x.elts),tuple(type(e).__name__ for e in x.elts)) for x in NODES]
ELTS=[r[1] for r in ROWS]
def test_exact_set_literal_count(): assert len(NODES)==0
def test_exact_set_literal_rows(): assert ROWS==[]
def test_exact_set_element_count_list(): assert ELTS==[] and sorted(ELTS)==[]
def test_exact_set_counts_by_elements():
    assert {e:ELTS.count(e) for e in set(ELTS)}=={}
    assert sum(ELTS)==0
def test_doc_set_literal_anchors_and_values():
    assert re.findall(r'(?i)set[- ]literal',DOC)==[]
    assert 'seed-gate set-literal' not in DOC.lower()
    assert re.findall(r'(?i)\bset\b',DOC)==['set']
    assert '`set -e`' in DOC
    assert 'seed_gate' not in DOC
    assert DOC.count('6/6')==3
    assert '1.40' in DOC
