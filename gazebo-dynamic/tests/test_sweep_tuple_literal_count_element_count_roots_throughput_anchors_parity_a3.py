"""2688 sweep.py tuple-literal count/element-count roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Count/roots are AST
Tuple nodes and their element counts; documented set is exact
sweep tuple-literal anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.Tuple)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,len(x.elts),type(x.ctx).__name__,tuple(type(e).__name__ for e in x.elts)) for x in NODES]
ELTS=[r[1] for r in ROWS]
def test_exact_tuple_literal_count(): assert len(NODES)==10
def test_exact_tuple_literal_rows(): assert ROWS==[(57, 3, 'Load', ('Constant', 'Constant', 'Constant')), (58, 4, 'Load', ('Constant', 'Constant', 'Constant', 'Constant')), (59, 4, 'Load', ('Constant', 'Constant', 'Constant', 'Constant')), (74, 3, 'Store', ('Name', 'Name', 'Name')), (182, 5, 'Load', ('Subscript', 'Subscript', 'Subscript', 'Subscript', 'Subscript')), (185, 5, 'Load', ('Name', 'Name', 'Attribute', 'Attribute', 'Attribute')), (186, 2, 'Store', ('Name', 'Name')), (188, 5, 'Store', ('Name', 'Name', 'Name', 'Name', 'Name')), (195, 3, 'Load', ('Subscript', 'Subscript', 'Subscript')), (215, 2, 'Load', ('Constant', 'Constant'))]
def test_exact_tuple_element_count_list(): assert ELTS==[3, 4, 4, 3, 5, 5, 2, 5, 3, 2]
def test_exact_tuple_counts_by_ctx_and_elements():
    assert {c:sum(1 for r in ROWS if r[2]==c) for c in {r[2] for r in ROWS}}=={'Load': 7, 'Store': 3}
    assert {e:ELTS.count(e) for e in set(ELTS)}=={2: 2, 3: 3, 4: 2, 5: 3}
def test_doc_tuple_literal_anchors_and_values():
    assert re.findall(r'(?i)tuple[- ]literal',DOC)==[]
    assert re.findall(r'(?i)tuple',DOC)==[]
    assert 'sweep tuple-literal' not in DOC.lower()
    assert '12/12' in DOC
    assert 'cycle 10.36' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
