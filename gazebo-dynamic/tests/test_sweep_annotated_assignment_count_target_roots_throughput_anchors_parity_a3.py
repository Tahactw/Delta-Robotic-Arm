"""2418 sweep.py annotated-assignment count/target roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Count/roots are AST AnnAssign
nodes and their target root names; documented set is exact annotated-assignment anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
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
    assert 'sweep annotated-assignment' not in DOC.lower()
    assert re.findall(r'(?i)annassign',DOC)==[]
    assert re.findall(r'(?i)annotat\w*',DOC)==[]
    assert '12/12 verified' in DOC and 'cycle 10.36' in DOC and 'saturation 0.79%' in DOC and '13.0 cubes/min claim are withdrawn' in DOC
