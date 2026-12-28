"""2686 pid_compare.py tuple-literal count/element-count roots vs PID.md (static).
AST/text only; target never imported/executed. Count/roots are AST
Tuple nodes and their element counts; documented set is exact
pid-compare tuple-literal anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.Tuple)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,len(x.elts),type(x.ctx).__name__,tuple(type(e).__name__ for e in x.elts)) for x in NODES]
ELTS=[r[1] for r in ROWS]
def test_exact_tuple_literal_count(): assert len(NODES)==37
def test_exact_tuple_literal_rows(): assert ROWS==[(27, 3, 'Store', ('Name', 'Name', 'Name')), (27, 3, 'Load', ('Constant', 'Constant', 'Constant')), (28, 2, 'Store', ('Name', 'Name')), (28, 2, 'Load', ('Constant', 'Constant')), (29, 4, 'Store', ('Name', 'Name', 'Name', 'Name')), (29, 4, 'Load', ('Constant', 'Constant', 'Constant', 'Constant')), (40, 2, 'Load', ('Name', 'Name')), (45, 2, 'Store', ('Name', 'Name')), (46, 2, 'Store', ('Name', 'Name')), (48, 3, 'Store', ('Name', 'Name', 'Name')), (48, 3, 'Load', ('Name', 'Constant', 'BinOp')), (57, 4, 'Load', ('Name', 'Name', 'Name', 'Name')), (63, 4, 'Store', ('Name', 'Name', 'Name', 'Name')), (65, 4, 'Store', ('Name', 'Name', 'Name', 'Name')), (66, 2, 'Load', ('Dict', 'Name')), (68, 4, 'Store', ('Name', 'Name', 'Name', 'Name')), (73, 4, 'Store', ('Name', 'Name', 'Name', 'Name')), (74, 4, 'Store', ('Name', 'Name', 'Name', 'Name')), (76, 4, 'Store', ('Name', 'Name', 'Name', 'Name')), (114, 2, 'Store', ('Name', 'Name')), (114, 2, 'Load', ('Dict', 'Dict')), (115, 2, 'Store', ('Name', 'Name')), (115, 2, 'Load', ('Tuple', 'Tuple')), (115, 2, 'Load', ('Constant', 'Constant')), (115, 2, 'Load', ('Constant', 'Name')), (116, 2, 'Load', ('Constant', 'Constant')), (118, 2, 'Store', ('Subscript', 'Subscript')), (120, 6, 'Load', ('Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant')), (123, 2, 'Store', ('Name', 'Name')), (138, 2, 'Store', ('Name', 'Name')), (140, 7, 'Load', ('Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant')), (147, 2, 'Store', ('Name', 'Name')), (147, 2, 'Load', ('Constant', 'Constant')), (148, 2, 'Store', ('Name', 'Name')), (148, 2, 'Load', ('Constant', 'Constant')), (149, 2, 'Load', ('Constant', 'Constant')), (159, 2, 'Load', ('Subscript', 'Subscript'))]
def test_exact_tuple_element_count_list(): assert ELTS==[3, 3, 2, 2, 4, 4, 2, 2, 2, 3, 3, 4, 4, 4, 2, 4, 4, 4, 4, 2, 2, 2, 2, 2, 2, 2, 2, 6, 2, 2, 7, 2, 2, 2, 2, 2, 2]
def test_exact_tuple_counts_by_ctx_and_elements():
    assert {c:sum(1 for r in ROWS if r[2]==c) for c in {r[2] for r in ROWS}}=={'Store': 19, 'Load': 18}
    assert {e:ELTS.count(e) for e in set(ELTS)}=={2: 22, 3: 4, 4: 9, 6: 1, 7: 1}
def test_doc_tuple_literal_anchors_and_values():
    assert re.findall(r'(?i)tuple[- ]literal',DOC)==[]
    assert re.findall(r'(?i)tuple',DOC)==[]
    assert 'pid-compare tuple-literal' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
