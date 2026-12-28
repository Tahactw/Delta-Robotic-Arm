"""3106 pid_compare.py none-literal count/value roots vs PID.md (static).
AST/text only; target never imported/executed. None literals are AST
Constant nodes whose value is None; documented set is exact
pid-compare none-literal anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
NODES=[x for x in ast.walk(TREE) if isinstance(x,ast.Constant) and x.value is None]
ROWS=sorted((x.lineno,x.col_offset) for x in NODES)
EXPECTED_ROWS=[]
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
EXPECTED_CONTEXTS=[]
def test_exact_none_literal_count(): assert len(ROWS)==0
def test_exact_none_literal_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_none_literal_context_roots(): assert CONTEXTS==EXPECTED_CONTEXTS
def test_none_literal_values_are_none(): assert all(x.value is None and type(x.value) is type(None) for x in NODES)
def test_doc_none_literal_anchors_and_values():
    assert re.findall(r'(?i)none-literal\w*|none literal\w*',DOC)==[]
    assert 'pid-compare none-literal' not in DOC.lower()
    assert re.findall(r'(?i)\bnone\b',DOC)==[]
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
