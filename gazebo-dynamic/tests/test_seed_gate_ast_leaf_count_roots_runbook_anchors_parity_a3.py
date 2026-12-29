"""3530 seed_gate.py ast-leaf count/roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Leaf = ast.AST node with no
ast.AST children via ast.iter_child_nodes; documented set is exact ast-leaf anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text()
NODES=list(ast.walk(ast.parse(SRC)));LEAVES=[x for x in NODES if not list(ast.iter_child_nodes(x))]
DIST=dict(sorted(collections.Counter(type(x).__name__ for x in LEAVES).items()))
def test_exact_ast_leaf_counts():
    assert len(NODES)==3025
    assert len(LEAVES)==1331
    assert len(NODES)-len(LEAVES)==1694
    assert len(DIST)==24
def test_exact_leaf_type_distribution():
    assert DIST=={'Add': 4, 'And': 6, 'BitOr': 1, 'Constant': 327, 'Continue': 1, 'Div': 8, 'Eq': 19, 'Gt': 3, 'GtE': 1, 'In': 4, 'IsNot': 3, 'Load': 755, 'Lt': 2, 'LtE': 3, 'Mult': 4, 'Not': 16, 'NotEq': 1, 'NotIn': 2, 'Or': 4, 'Store': 147, 'Sub': 1, 'alias': 15, 'arg': 2, 'arguments': 2}
def test_exact_leaf_roots_singletons_and_top():
    assert sorted(DIST)==['Add', 'And', 'BitOr', 'Constant', 'Continue', 'Div', 'Eq', 'Gt', 'GtE', 'In', 'IsNot', 'Load', 'Lt', 'LtE', 'Mult', 'Not', 'NotEq', 'NotIn', 'Or', 'Store', 'Sub', 'alias', 'arg', 'arguments']
    assert sorted(k for k,v in DIST.items() if v==1)==['BitOr', 'Continue', 'GtE', 'NotEq', 'Sub']
    assert collections.Counter(type(x).__name__ for x in LEAVES).most_common(5)==[('Load', 755), ('Constant', 327), ('Store', 147), ('Eq', 19), ('Not', 16)]
def test_absent_leaf_types_pinned_zero():
    for k in ['Del', 'FloorDiv', 'Mod', 'Pow', 'USub', 'UAdd', 'Invert', 'Is', 'BitAnd', 'BitXor', 'LShift', 'RShift', 'MatMult', 'Dict', 'List', 'Tuple', 'Set', 'Break', 'Pass', 'keyword', 'comprehension', 'withitem', 'match_case']:
        assert DIST.get(k,0)==0
def test_doc_ast_leaf_anchors_and_values():
    assert re.findall(r'(?i)ast[-_ ]leaf\w*',DOC)==[]
    assert re.findall(r'(?i)leaf\w*',DOC)==[]
    assert 'seed-gate ast-leaf' not in DOC.lower()
    assert '6/6 verified' in DOC
    assert '1.40 N·m' in DOC
    assert 'seed_gate' not in DOC
