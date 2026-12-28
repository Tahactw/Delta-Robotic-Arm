"""2687 seed_gate.py tuple-literal count/element-count roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Count/roots are AST
Tuple nodes and their element counts; documented set is exact
seed-gate tuple-literal anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.Tuple)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,len(x.elts),type(x.ctx).__name__,tuple(type(e).__name__ for e in x.elts)) for x in NODES]
ELTS=[r[1] for r in ROWS]
def test_exact_tuple_literal_count(): assert len(NODES)==45
def test_exact_tuple_literal_rows(): assert ROWS==[(61, 2, 'Load', ('Constant', 'Constant')), (109, 3, 'Load', ('Name', 'Name', 'Name')), (116, 3, 'Load', ('Name', 'Name', 'Attribute')), (128, 2, 'Store', ('Name', 'Name')), (128, 2, 'Load', ('Tuple', 'Tuple')), (128, 2, 'Load', ('Constant', 'Name')), (128, 2, 'Load', ('Constant', 'Name')), (131, 3, 'Load', ('Name', 'Name', 'Name')), (137, 2, 'Load', ('Name', 'Name')), (144, 5, 'Load', ('Name', 'Name', 'Name', 'Name', 'Name')), (160, 2, 'Store', ('Name', 'Name')), (168, 3, 'Load', ('Name', 'Name', 'Attribute')), (173, 5, 'Load', ('Name', 'BinOp', 'Call', 'Name', 'BinOp')), (177, 3, 'Store', ('Name', 'Name', 'Name')), (178, 5, 'Store', ('Name', 'Name', 'Name', 'Name', 'Name')), (194, 5, 'Load', ('Constant', 'Attribute', 'Constant', 'Attribute', 'Constant')), (195, 5, 'Load', ('Constant', 'Name', 'Constant', 'Attribute', 'Constant')), (196, 5, 'Load', ('Constant', 'Name', 'Constant', 'Attribute', 'Constant')), (197, 5, 'Load', ('Constant', 'Name', 'Constant', 'Attribute', 'Constant')), (199, 5, 'Store', ('Name', 'Name', 'Name', 'Name', 'Name')), (252, 3, 'Load', ('Constant', 'Constant', 'Constant')), (253, 3, 'Load', ('Constant', 'Constant', 'Constant')), (265, 2, 'Store', ('Name', 'Tuple')), (265, 2, 'Store', ('Name', 'Name')), (283, 2, 'Load', ('Name', 'Subscript')), (290, 2, 'Load', ('Constant', 'List')), (291, 2, 'Load', ('IfExp', 'Attribute')), (293, 2, 'Store', ('Name', 'Name')), (295, 2, 'Store', ('Name', 'Name')), (297, 2, 'Store', ('Name', 'Name')), (297, 3, 'Load', ('Constant', 'Constant', 'Constant')), (299, 2, 'Store', ('Name', 'Name')), (299, 3, 'Load', ('Constant', 'Constant', 'Constant')), (302, 2, 'Store', ('Name', 'Name')), (302, 3, 'Load', ('Constant', 'Constant', 'Constant')), (304, 2, 'Store', ('Name', 'Name')), (306, 2, 'Store', ('Name', 'Name')), (308, 2, 'Store', ('Name', 'Name')), (310, 2, 'Store', ('Name', 'Name')), (312, 2, 'Store', ('Name', 'Name')), (312, 3, 'Load', ('Constant', 'Call', 'Constant')), (314, 2, 'Store', ('Name', 'Name')), (314, 3, 'Load', ('Constant', 'Call', 'Constant')), (316, 2, 'Store', ('Name', 'Name')), (389, 2, 'Store', ('Name', 'Name'))]
def test_exact_tuple_element_count_list(): assert ELTS==[2, 3, 3, 2, 2, 2, 2, 3, 2, 5, 2, 3, 5, 3, 5, 5, 5, 5, 5, 5, 3, 3, 2, 2, 2, 2, 2, 2, 2, 2, 3, 2, 3, 2, 3, 2, 2, 2, 2, 2, 3, 2, 3, 2, 2]
def test_exact_tuple_counts_by_ctx_and_elements():
    assert {c:sum(1 for r in ROWS if r[2]==c) for c in {r[2] for r in ROWS}}=={'Load': 25, 'Store': 20}
    assert {e:ELTS.count(e) for e in set(ELTS)}=={2: 25, 3: 12, 5: 8}
def test_doc_tuple_literal_anchors_and_values():
    assert re.findall(r'(?i)tuple[- ]literal',DOC)==[]
    assert re.findall(r'(?i)tuple',DOC)==[]
    assert 'seed-gate tuple-literal' not in DOC.lower()
    assert DOC.count('6/6 verified')>=1
    assert '1.40' in DOC
    assert 'seed_gate' not in DOC
