"""2776 pid_compare.py set-literal count/element-count roots vs PID.md (static).
AST/text only; target never imported/executed. Count/roots are AST
Set nodes and their element counts; documented set is exact
pid-compare set-literal anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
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
    assert 'pid-compare set-literal' not in DOC.lower()
    assert re.findall(r'(?i)\bset\b',DOC)==[]
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
