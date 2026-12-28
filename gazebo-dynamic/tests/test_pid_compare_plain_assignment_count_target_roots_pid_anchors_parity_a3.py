"""2956 pid_compare.py plain-assignment count/target roots vs PID.md (static).
AST/text only; target never imported/executed. Rows are AST Assign:
(line,target-types,value-type,target-count);
documented set is exact pid-compare plain-assignment anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.Assign):
            rows.append((x.lineno,tuple(type(t).__name__ for t in x.targets),type(x.value).__name__,len(x.targets)))
    return sorted(rows)
ROWS=_rows()
EXPECTED_ROWS=[(27, ('Tuple',), 'Tuple', 1), (28, ('Tuple',), 'Tuple', 1), (29, ('Tuple',), 'Tuple', 1), (30, ('Name',), 'Constant', 1), (34, ('Name',), 'Call', 1), (35, ('Name',), 'BinOp', 1), (36, ('Name',), 'BinOp', 1), (38, ('Name',), 'BinOp', 1), (45, ('Tuple',), 'Call', 1), (46, ('Tuple',), 'Call', 1), (47, ('Name',), 'Call', 1), (48, ('Tuple',), 'Tuple', 1), (49, ('Name',), 'List', 1), (51, ('Name',), 'BinOp', 1), (52, ('Name',), 'BinOp', 1), (53, ('Name',), 'BinOp', 1), (54, ('Name',), 'Call', 1), (55, ('Attribute',), 'Call', 1), (58, ('Name',), 'BinOp', 1), (62, ('Name',), 'BinOp', 1), (63, ('Name',), 'Call', 1), (65, ('Name',), 'ListComp', 1), (83, ('Name',), 'Call', 1), (85, ('Name',), 'ListComp', 1), (88, ('Name',), 'ListComp', 1), (89, ('Name',), 'ListComp', 1), (107, ('Name',), 'Call', 1), (111, ('Name',), 'Call', 1), (114, ('Tuple',), 'Tuple', 1), (117, ('Name',), 'JoinedStr', 1), (118, ('Tuple',), 'Call', 1), (119, ('Name',), 'ListComp', 1), (121, ('Name',), 'Dict', 1), (123, ('Tuple',), 'Call', 1), (124, ('Subscript',), 'Call', 1), (126, ('Name',), 'Dict', 1), (134, ('Name',), 'Call', 1), (147, ('Tuple',), 'Call', 1), (150, ('Name',), 'Subscript', 1)]
def test_exact_plain_assignment_count(): assert len(ROWS)==39
def test_exact_plain_assignment_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_target_roots():
    assert dict(sorted(collections.Counter(t for r in ROWS for t in r[1]).items()))=={'Attribute': 1, 'Name': 27, 'Subscript': 1, 'Tuple': 10}
def test_exact_value_and_target_count_roots():
    assert dict(sorted(collections.Counter(r[2] for r in ROWS).items()))=={'BinOp': 8, 'Call': 15, 'Constant': 1, 'Dict': 2, 'JoinedStr': 1, 'List': 1, 'ListComp': 5, 'Subscript': 1, 'Tuple': 5}
    assert dict(sorted(collections.Counter(str(r[3]) for r in ROWS).items(),key=lambda kv:int(kv[0])))=={'1': 39}
def test_doc_plain_assignment_anchors_and_values():
    assert re.findall(r'(?i)plain-assignment\w*|plain assignment\w*',DOC)==[]
    assert re.findall(r'(?i)assign\w*',DOC)==[]
    assert 'pid-compare plain-assignment' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
