"""2987 seed_gate.py numeric-literal count/value roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Rows are AST Constant
int/float/complex excluding bool: (line,type,repr(value));
documented set is exact seed-gate numeric-literal anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.Constant) and isinstance(x.value,(int,float,complex)) and not isinstance(x.value,bool):
            rows.append((x.lineno,type(x.value).__name__,repr(x.value)))
    return sorted(rows)
ROWS=_rows();VALUES=[eval(r[2]) for r in ROWS]
EXPECTED_ROWS=[(61, 'int', '42'), (61, 'int', '7'), (62, 'float', '1.4'), (63, 'float', '100.0'), (64, 'float', '0.5'), (65, 'float', '5.0'), (66, 'float', '5.0'), (77, 'int', '0'), (78, 'int', '0'), (79, 'int', '0'), (81, 'int', '0'), (85, 'int', '0'), (126, 'int', '0'), (129, 'int', '0'), (150, 'int', '0'), (160, 'int', '2'), (166, 'float', '1e-09'), (166, 'int', '1'), (167, 'int', '1'), (173, 'float', '100.0'), (186, 'float', '100.0'), (247, 'int', '7'), (249, 'int', '6'), (250, 'int', '6'), (251, 'int', '6'), (252, 'float', '0.2'), (252, 'float', '0.3'), (252, 'float', '0.4'), (253, 'float', '0.1'), (253, 'float', '0.2'), (253, 'float', '0.3'), (266, 'float', '0.011'), (288, 'int', '7'), (291, 'int', '0'), (291, 'int', '0'), (295, 'int', '5'), (297, 'float', '0.6'), (297, 'float', '0.6'), (297, 'float', '0.6'), (299, 'float', '0.1'), (299, 'float', '0.1'), (299, 'float', '6.0'), (302, 'float', '0.0'), (302, 'float', '0.0'), (302, 'float', '1.4'), (310, 'int', '42'), (310, 'int', '6'), (310, 'int', '6'), (310, 'int', '6'), (312, 'float', '0.2'), (312, 'float', '0.3'), (314, 'float', '0.1'), (314, 'float', '0.3'), (316, 'int', '7'), (323, 'int', '0'), (324, 'int', '5'), (325, 'int', '1'), (326, 'int', '2'), (327, 'int', '2'), (330, 'int', '0'), (330, 'int', '1'), (351, 'int', '0'), (390, 'int', '0'), (392, 'int', '2'), (393, 'int', '0'), (395, 'int', '2'), (396, 'int', '100'), (396, 'int', '100'), (398, 'int', '2'), (409, 'int', '2'), (415, 'int', '2'), (418, 'int', '0'), (418, 'int', '1')]
def test_exact_numeric_literal_count(): assert len(ROWS)==73
def test_exact_numeric_literal_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_type_roots():
    assert dict(sorted(collections.Counter(r[1] for r in ROWS).items()))=={'float': 28, 'int': 45}
def test_exact_unique_zero_one_roots():
    assert len(set(VALUES))==17
    assert sum(1 for v in VALUES if v==0)==18
    assert sum(1 for v in VALUES if v==1)==5
def test_doc_numeric_literal_anchors_and_values():
    assert re.findall(r'(?i)numeric-literal\w*|numeric literal\w*',DOC)==[]
    assert re.findall(r'(?i)numeric\w*',DOC)==[]
    assert re.findall(r'(?i)literal\w*',DOC)==[]
    assert 'seed-gate numeric-literal' not in DOC.lower()
    assert 'seed_gate' not in DOC
    assert '6/6 verified' in DOC
    assert '1.40 N·m' in DOC
