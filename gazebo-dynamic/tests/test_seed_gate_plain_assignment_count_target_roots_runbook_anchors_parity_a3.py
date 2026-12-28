"""2957 seed_gate.py plain-assignment count/target roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Rows are AST Assign:
(line,target-types,value-type,target-count);
documented set is exact seed-gate plain-assignment anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.Assign):
            rows.append((x.lineno,tuple(type(t).__name__ for t in x.targets),type(x.value).__name__,len(x.targets)))
    return sorted(rows)
ROWS=_rows()
EXPECTED_ROWS=[(61, ('Name',), 'Tuple', 1), (62, ('Name',), 'Constant', 1), (63, ('Name',), 'Constant', 1), (64, ('Name',), 'Constant', 1), (65, ('Name',), 'Constant', 1), (66, ('Name',), 'Constant', 1), (67, ('Name',), 'Call', 1), (103, ('Name',), 'Call', 1), (111, ('Name',), 'BinOp', 1), (115, ('Name',), 'Call', 1), (120, ('Name',), 'Call', 1), (123, ('Name',), 'Call', 1), (124, ('Name',), 'Call', 1), (125, ('Name',), 'Call', 1), (136, ('Name',), 'Call', 1), (146, ('Name',), 'BinOp', 1), (150, ('Name',), 'Constant', 1), (153, ('Name',), 'Call', 1), (154, ('Name',), 'BoolOp', 1), (157, ('Name',), 'ListComp', 1), (162, ('Name',), 'ListComp', 1), (172, ('Name',), 'Call', 1), (177, ('Tuple',), 'Call', 1), (178, ('Tuple',), 'Call', 1), (181, ('Name',), 'Call', 1), (193, ('Name',), 'List', 1), (200, ('Name',), 'IfExp', 1), (217, ('Name',), 'List', 1), (224, ('Name',), 'JoinedStr', 1), (240, ('Name',), 'Call', 1), (259, ('Name',), 'IfExp', 1), (264, ('Name',), 'List', 1), (281, ('Name',), 'Call', 1), (285, ('Name',), 'Call', 1), (288, ('Name',), 'Call', 1), (293, ('Tuple',), 'Call', 1), (295, ('Tuple',), 'Call', 1), (297, ('Tuple',), 'Call', 1), (299, ('Tuple',), 'Call', 1), (302, ('Tuple',), 'Call', 1), (304, ('Tuple',), 'Call', 1), (306, ('Tuple',), 'Call', 1), (308, ('Tuple',), 'Call', 1), (310, ('Tuple',), 'Call', 1), (312, ('Tuple',), 'Call', 1), (314, ('Tuple',), 'Call', 1), (316, ('Tuple',), 'Call', 1), (321, ('Name',), 'Call', 1), (336, ('Name',), 'Call', 1), (340, ('Name',), 'Call', 1), (351, ('Name',), 'Call', 1), (379, ('Name',), 'Call', 1), (382, ('Name',), 'Call', 1), (399, ('Name',), 'IfExp', 1), (405, ('Name',), 'Call', 1), (406, ('Name',), 'Call', 1)]
def test_exact_plain_assignment_count(): assert len(ROWS)==56
def test_exact_plain_assignment_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_target_roots():
    assert dict(sorted(collections.Counter(t for r in ROWS for t in r[1]).items()))=={'Name': 42, 'Tuple': 14}
def test_exact_value_and_target_count_roots():
    assert dict(sorted(collections.Counter(r[2] for r in ROWS).items()))=={'BinOp': 2, 'BoolOp': 1, 'Call': 37, 'Constant': 6, 'IfExp': 3, 'JoinedStr': 1, 'List': 3, 'ListComp': 2, 'Tuple': 1}
    assert dict(sorted(collections.Counter(str(r[3]) for r in ROWS).items(),key=lambda kv:int(kv[0])))=={'1': 56}
def test_doc_plain_assignment_anchors_and_values():
    assert re.findall(r'(?i)plain-assignment\w*|plain assignment\w*',DOC)==[]
    assert re.findall(r'(?i)assign\w*',DOC)==[]
    assert 'seed-gate plain-assignment' not in DOC.lower()
    assert 'seed_gate' not in DOC
    assert '6/6 verified' in DOC
    assert '1.40 N·m' in DOC
