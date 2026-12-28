"""3107 seed_gate.py none-literal count/value roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. None literals are AST
Constant nodes whose value is None; documented set is exact
seed-gate none-literal anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
NODES=[x for x in ast.walk(TREE) if isinstance(x,ast.Constant) and x.value is None]
ROWS=sorted((x.lineno,x.col_offset) for x in NODES)
EXPECTED_ROWS=[(80, 40), (82, 39), (83, 38), (84, 38), (121, 24), (254, 33), (257, 5), (259, 49), (276, 63), (378, 41), (379, 63), (379, 73)]
PARENTS={}
for _node in ast.walk(TREE):
    for _child in ast.iter_child_nodes(_node):PARENTS[_child]=_node
def _ctx(x):
    p=PARENTS.get(x);kind=type(p).__name__ if p else "None";detail=""
    if isinstance(p,ast.Compare):detail=",".join(type(o).__name__ for o in p.ops)
    elif isinstance(p,ast.keyword):detail=p.arg or "**"
    elif isinstance(p,ast.arguments):detail="default"
    return (x.lineno,x.col_offset,kind,detail)
CONTEXTS=sorted(_ctx(x) for x in NODES)
EXPECTED_CONTEXTS=[(80, 40, 'AnnAssign', ''), (82, 39, 'AnnAssign', ''), (83, 38, 'AnnAssign', ''), (84, 38, 'AnnAssign', ''), (121, 24, 'Compare', 'IsNot'), (254, 33, 'arguments', 'default'), (257, 5, 'FunctionDef', ''), (259, 49, 'Compare', 'IsNot'), (276, 63, 'FunctionDef', ''), (378, 41, 'arguments', 'default'), (379, 63, 'Compare', 'IsNot'), (379, 73, 'IfExp', '')]
def test_exact_none_literal_count(): assert len(ROWS)==12
def test_exact_none_literal_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_none_literal_context_roots(): assert CONTEXTS==EXPECTED_CONTEXTS
def test_none_literal_values_are_none(): assert all(x.value is None and type(x.value) is type(None) for x in NODES)
def test_doc_none_literal_anchors_and_values():
    assert re.findall(r'(?i)none-literal\w*|none literal\w*',DOC)==[]
    assert 'seed-gate none-literal' not in DOC.lower()
    assert re.findall(r'(?i)\bnone\b',DOC)==[]
    assert '6/6 verified' in DOC
    assert '1.40' in DOC
    assert 'seed_gate' not in DOC
