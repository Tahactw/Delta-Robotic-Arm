"""2388 sweep.py del-statement count/target roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Count/roots are AST Delete
nodes and their target root names; documented set is exact del-statement anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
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
    assert 'sweep del-statement' not in DOC.lower()
    assert re.findall(r'(?i)\bdel\b',DOC)==[]
    assert re.findall(r'(?i)\bdelete\w*',DOC)==[]
    assert '12/12 verified' in DOC and 'cycle 10.36 s/cube,\nsaturation 0.79%' in DOC and '13.0 cubes/min claim are withdrawn' in DOC
