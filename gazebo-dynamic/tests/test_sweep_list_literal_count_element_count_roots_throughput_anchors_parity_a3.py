"""2718 sweep.py list-literal count/element-count roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Count/roots are AST
List nodes and their element counts; documented set is exact
sweep list-literal anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.List)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,len(x.elts),type(x.ctx).__name__,tuple(type(e).__name__ for e in x.elts)) for x in NODES]
ELTS=[r[1] for r in ROWS]
def test_exact_list_literal_count(): assert len(NODES)==7
def test_exact_list_literal_rows(): assert ROWS==[(64, 0, 'Load', ()), (95, 0, 'Load', ()), (146, 6, 'Load', ('Attribute', 'Constant', 'Constant', 'Call', 'Constant', 'Call')), (150, 4, 'Load', ('Constant', 'Constant', 'Constant', 'Constant')), (153, 9, 'Load', ('Attribute', 'Constant', 'Constant', 'Call', 'Constant', 'Call', 'Constant', 'Call', 'Constant')), (182, 1, 'Load', ('Tuple',)), (187, 0, 'Load', ())]
def test_exact_list_element_count_list(): assert ELTS==[0, 0, 6, 4, 9, 1, 0] and sorted(ELTS)==[0, 0, 0, 1, 4, 6, 9]
def test_exact_list_counts_by_ctx_and_elements():
    assert {c:sum(1 for r in ROWS if r[2]==c) for c in {r[2] for r in ROWS}}=={ 'Load': 7 }
    assert {e:ELTS.count(e) for e in set(ELTS)}=={ 0: 3, 1: 1, 4: 1, 6: 1, 9: 1 }
def test_doc_list_literal_anchors_and_values():
    assert re.findall(r'(?i)list[- ]literal',DOC)==[]
    assert re.findall(r'(?i)list',DOC)==[]
    assert 'sweep list-literal' not in DOC.lower()
    assert '12/12' in DOC
    assert '10.36' in DOC
    assert '0.79%' in DOC
    assert '13.0' in DOC
