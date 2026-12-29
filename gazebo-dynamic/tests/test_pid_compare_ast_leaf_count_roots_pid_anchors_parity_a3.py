"""3529 pid_compare.py ast-leaf count/roots vs PID.md (static).
AST/text only; target never imported/executed. Leaf = ast.AST node with no
ast.AST children via ast.iter_child_nodes; documented set is exact ast-leaf anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text()
NODES=list(ast.walk(ast.parse(SRC)));LEAVES=[x for x in NODES if not list(ast.iter_child_nodes(x))]
DIST=dict(sorted(collections.Counter(type(x).__name__ for x in LEAVES).items()))
def test_exact_ast_leaf_counts():
    assert len(NODES)==1606
    assert len(LEAVES)==753
    assert len(NODES)-len(LEAVES)==853
    assert len(DIST)==17
def test_exact_leaf_type_distribution():
    assert DIST=={'Add': 12, 'Constant': 155, 'Dict': 3, 'Div': 12, 'Eq': 3, 'Gt': 1, 'GtE': 1, 'Load': 385, 'Mult': 24, 'Not': 1, 'Pow': 2, 'Store': 126, 'Sub': 5, 'USub': 3, 'alias': 11, 'arg': 8, 'arguments': 1}
def test_exact_leaf_roots_singletons_and_top():
    assert sorted(DIST)==['Add', 'Constant', 'Dict', 'Div', 'Eq', 'Gt', 'GtE', 'Load', 'Mult', 'Not', 'Pow', 'Store', 'Sub', 'USub', 'alias', 'arg', 'arguments']
    assert sorted(k for k,v in DIST.items() if v==1)==['Gt', 'GtE', 'Not', 'arguments']
    assert collections.Counter(type(x).__name__ for x in LEAVES).most_common(5)==[('Load', 385), ('Constant', 155), ('Store', 126), ('Mult', 24), ('Add', 12)]
def test_absent_leaf_types_pinned_zero():
    for k in ['Del', 'FloorDiv', 'Mod', 'UAdd', 'Invert', 'And', 'Or', 'NotEq', 'Lt', 'LtE', 'Is', 'IsNot', 'In', 'NotIn', 'BitAnd', 'BitOr', 'BitXor', 'LShift', 'RShift', 'MatMult', 'List', 'Tuple', 'Set', 'Continue', 'Break', 'Pass', 'keyword', 'comprehension', 'withitem', 'match_case']:
        assert DIST.get(k,0)==0
def test_doc_ast_leaf_anchors_and_values():
    assert re.findall(r'(?i)ast[-_ ]leaf\w*',DOC)==[]
    assert re.findall(r'(?i)leaf\w*',DOC)==[]
    assert 'pid-compare ast-leaf' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
