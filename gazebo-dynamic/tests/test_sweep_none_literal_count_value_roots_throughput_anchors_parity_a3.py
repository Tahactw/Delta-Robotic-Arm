"""3108 sweep.py none-literal count/value roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. None literals are AST
Constant nodes whose value is None; documented set is exact
sweep none-literal anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
NODES=[x for x in ast.walk(TREE) if isinstance(x,ast.Constant) and x.value is None]
ROWS=sorted((x.lineno,x.col_offset) for x in NODES)
EXPECTED_ROWS=[(202, 14), (219, 37), (223, 19)]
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
EXPECTED_CONTEXTS=[(202, 14, 'arguments', 'default'), (219, 37, 'keyword', 'default'), (223, 19, 'Compare', 'Is')]
def test_exact_none_literal_count(): assert len(ROWS)==3
def test_exact_none_literal_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_none_literal_context_roots(): assert CONTEXTS==EXPECTED_CONTEXTS
def test_none_literal_values_are_none(): assert all(x.value is None and type(x.value) is type(None) for x in NODES)
def test_doc_none_literal_anchors_and_values():
    assert re.findall(r'(?i)none-literal\w*|none literal\w*',DOC)==[]
    assert 'sweep none-literal' not in DOC.lower()
    assert re.findall(r'(?i)\bnone\b',DOC)==['None']
    assert '`scenario.ik_angles` is None there' in DOC
    assert '12/12' in DOC
    assert '10.36' in DOC
    assert '0.79%' in DOC
    assert '13.0' in DOC
