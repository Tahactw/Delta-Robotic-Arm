"""2416 pid_compare.py annotated-assignment count/target roots vs PID.md (static).
AST/text only; target never imported/executed. Count/roots are AST AnnAssign
nodes and their target root names; documented set is exact annotated-assignment anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
def _root(x):
    while isinstance(x,(ast.Attribute,ast.Subscript)): x=x.value
    return x.id if isinstance(x,ast.Name) else None
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.AnnAssign)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,type(x.target).__name__,_root(x.target),ast.unparse(x.annotation),x.value is not None) for x in NODES]
def test_exact_annassign_count(): assert len(NODES)==0
def test_exact_annassign_rows(): assert ROWS==[]
def test_exact_target_root_set(): assert sorted({r[2] for r in ROWS if r[2]})==sorted(set())
def test_no_annotated_assignment_phrase_in_source(): assert 'annotated-assignment' not in SRC.lower() and 'annassign' not in SRC.lower()
def test_doc_annotated_assignment_anchors_and_values():
    assert re.findall(r'(?i)annotated[- ]assignment',DOC)==[]
    assert 'pid-compare annotated-assignment' not in DOC.lower()
    assert re.findall(r'(?i)annassign',DOC)==[]
    assert re.findall(r'(?i)annotat\w*',DOC)==[]
    assert 'kp=8, kd=0.55, ki=1.2' in DOC and 'clamp ±0.03' in DOC and 'hard cap 1.40' in DOC and 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
