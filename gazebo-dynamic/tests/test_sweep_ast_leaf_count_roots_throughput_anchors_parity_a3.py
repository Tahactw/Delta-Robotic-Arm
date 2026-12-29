"""3531 sweep.py ast-leaf count/roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Leaf = ast.AST node with no
ast.AST children via ast.iter_child_nodes; documented set is exact ast-leaf anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text()
NODES=list(ast.walk(ast.parse(SRC)));LEAVES=[x for x in NODES if not list(ast.iter_child_nodes(x))]
DIST=dict(sorted(collections.Counter(type(x).__name__ for x in LEAVES).items()))
def test_exact_ast_leaf_counts():
    assert len(NODES)==1387
    assert len(LEAVES)==638
    assert len(NODES)-len(LEAVES)==749
    assert len(DIST)==13
def test_exact_leaf_type_distribution():
    assert DIST=={'Constant': 165, 'Eq': 3, 'FloorDiv': 1, 'Gt': 1, 'Is': 1, 'Load': 383, 'Mult': 1, 'Not': 2, 'Store': 48, 'Sub': 2, 'USub': 2, 'alias': 10, 'arg': 19}
def test_exact_leaf_roots_singletons_and_top():
    assert sorted(DIST)==['Constant', 'Eq', 'FloorDiv', 'Gt', 'Is', 'Load', 'Mult', 'Not', 'Store', 'Sub', 'USub', 'alias', 'arg']
    assert sorted(k for k,v in DIST.items() if v==1)==['FloorDiv', 'Gt', 'Is', 'Mult']
    assert collections.Counter(type(x).__name__ for x in LEAVES).most_common(5)==[('Load', 383), ('Constant', 165), ('Store', 48), ('arg', 19), ('alias', 10)]
def test_absent_leaf_types_pinned_zero():
    for k in ['Del', 'arguments', 'Add', 'Div', 'Mod', 'Pow', 'UAdd', 'Invert', 'And', 'Or', 'NotEq', 'Lt', 'LtE', 'GtE', 'IsNot', 'In', 'NotIn', 'BitAnd', 'BitOr', 'BitXor', 'LShift', 'RShift', 'MatMult', 'Dict', 'List', 'Tuple', 'Set', 'Continue', 'Break', 'Pass', 'keyword', 'comprehension', 'withitem', 'match_case']:
        assert DIST.get(k,0)==0
def test_doc_ast_leaf_anchors_and_values():
    assert re.findall(r'(?i)ast[-_ ]leaf\w*',DOC)==[]
    assert re.findall(r'(?i)leaf\w*',DOC)==[]
    assert 'sweep ast-leaf' not in DOC.lower()
    assert 'MEASURED-VERIFIED 12/12' in DOC
    assert 'cycle 10.36 s/cube' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
