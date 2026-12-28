"""2716 pid_compare.py list-literal count/element-count roots vs PID.md (static).
AST/text only; target never imported/executed. Count/roots are AST
List nodes and their element counts; documented set is exact
pid-compare list-literal anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.List)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,len(x.elts),type(x.ctx).__name__,tuple(type(e).__name__ for e in x.elts)) for x in NODES]
ELTS=[r[1] for r in ROWS]
def test_exact_list_literal_count(): assert len(NODES)==4
def test_exact_list_literal_rows(): assert ROWS==[(49, 0, 'Load', ()), (108, 0, 'Load', ()), (135, 8, 'Load', ('Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant')), (139, 1, 'Load', ('Name',))]
def test_exact_list_element_count_list(): assert ELTS==[0, 0, 8, 1] and sorted(ELTS)==[0, 0, 1, 8]
def test_exact_list_counts_by_ctx_and_elements():
    assert {c:sum(1 for r in ROWS if r[2]==c) for c in {r[2] for r in ROWS}}=={ 'Load': 4 }
    assert {e:ELTS.count(e) for e in set(ELTS)}=={ 0: 2, 1: 1, 8: 1 }
def test_doc_list_literal_anchors_and_values():
    assert re.findall(r'(?i)list[- ]literal',DOC)==[]
    assert re.findall(r'(?i)list',DOC)==[]
    assert 'pid-compare list-literal' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
