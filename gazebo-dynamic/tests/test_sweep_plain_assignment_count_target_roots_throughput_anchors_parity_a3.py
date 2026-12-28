"""2958 sweep.py plain-assignment count/target roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Rows are AST Assign:
(line,target-types,value-type,target-count);
documented set is exact sweep plain-assignment anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.Assign):
            rows.append((x.lineno,tuple(type(t).__name__ for t in x.targets),type(x.value).__name__,len(x.targets)))
    return sorted(rows)
ROWS=_rows()
EXPECTED_ROWS=[(56, ('Name',), 'Call', 1), (57, ('Name',), 'Tuple', 1), (58, ('Name',), 'Tuple', 1), (59, ('Name',), 'Tuple', 1), (64, ('Name',), 'IfExp', 1), (66, ('Name',), 'Call', 1), (73, ('Name',), 'ListComp', 1), (76, ('Name',), 'ListComp', 1), (95, ('Name',), 'List', 1), (96, ('Name',), 'Call', 1), (99, ('Name',), 'UnaryOp', 1), (116, ('Name',), 'Call', 1), (121, ('Name',), 'Call', 1), (123, ('Name',), 'Dict', 1), (131, ('Name',), 'Call', 1), (133, ('Name',), 'Call', 1), (141, ('Name',), 'Call', 1), (161, ('Name',), 'Call', 1), (162, ('Name',), 'Call', 1), (173, ('Subscript',), 'Subscript', 1), (174, ('Subscript',), 'Call', 1), (181, ('Name',), 'Attribute', 1), (182, ('Name',), 'List', 1), (185, ('Name',), 'ListComp', 1), (187, ('Name',), 'List', 1), (193, ('Name',), 'ListComp', 1), (195, ('Name',), 'Call', 1), (203, ('Name',), 'Call', 1), (220, ('Name',), 'Call', 1), (224, ('Attribute',), 'Call', 1)]
def test_exact_plain_assignment_count(): assert len(ROWS)==30
def test_exact_plain_assignment_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_target_roots():
    assert dict(sorted(collections.Counter(t for r in ROWS for t in r[1]).items()))=={'Attribute': 1, 'Name': 27, 'Subscript': 2}
def test_exact_value_and_target_count_roots():
    assert dict(sorted(collections.Counter(r[2] for r in ROWS).items()))=={'Attribute': 1, 'Call': 15, 'Dict': 1, 'IfExp': 1, 'List': 3, 'ListComp': 4, 'Subscript': 1, 'Tuple': 3, 'UnaryOp': 1}
    assert dict(sorted(collections.Counter(str(r[3]) for r in ROWS).items(),key=lambda kv:int(kv[0])))=={'1': 30}
def test_doc_plain_assignment_anchors_and_values():
    assert re.findall(r'(?i)plain-assignment\w*|plain assignment\w*',DOC)==[]
    assert re.findall(r'(?i)assign\w*',DOC)==[]
    assert 'sweep plain-assignment' not in DOC.lower()
    assert '12/12 verified' in DOC
    assert 'cycle 10.36 s/cube' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
