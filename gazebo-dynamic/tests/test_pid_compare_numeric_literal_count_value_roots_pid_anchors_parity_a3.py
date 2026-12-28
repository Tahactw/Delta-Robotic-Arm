"""2986 pid_compare.py numeric-literal count/value roots vs PID.md (static).
AST/text only; target never imported/executed. Rows are AST Constant
int/float/complex excluding bool: (line,type,repr(value));
documented set is exact pid-compare numeric-literal anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.Constant) and isinstance(x.value,(int,float,complex)) and not isinstance(x.value,bool):
            rows.append((x.lineno,type(x.value).__name__,repr(x.value)))
    return sorted(rows)
ROWS=_rows();VALUES=[eval(r[2]) for r in ROWS]
EXPECTED_ROWS=[(24, 'int', '0'), (27, 'float', '0.55'), (27, 'float', '1.2'), (27, 'float', '8.0'), (28, 'float', '0.011'), (28, 'float', '0.02'), (29, 'float', '0.001'), (29, 'float', '0.2'), (29, 'float', '0.24'), (29, 'float', '3.0'), (30, 'float', '0.03'), (35, 'float', '3.0'), (35, 'int', '2'), (36, 'int', '2'), (37, 'int', '2'), (46, 'float', '0.0'), (48, 'float', '0.0'), (50, 'int', '1'), (58, 'float', '0.01'), (62, 'float', '0.02'), (64, 'float', '0.0'), (65, 'float', '0.5'), (68, 'float', '0.0'), (69, 'int', '100'), (71, 'int', '1000'), (73, 'int', '1000'), (77, 'int', '100'), (87, 'int', '0'), (89, 'int', '3'), (92, 'int', '1000'), (93, 'int', '1000'), (96, 'int', '100'), (102, 'int', '0'), (103, 'int', '1'), (115, 'float', '0.0'), (116, 'float', '0.0'), (116, 'float', '0.05'), (119, 'float', '0.05'), (119, 'int', '0'), (120, 'float', '0.0'), (120, 'float', '0.3'), (120, 'float', '0.6'), (120, 'float', '1.2'), (120, 'float', '2.4'), (120, 'float', '4.8'), (123, 'int', '1'), (126, 'float', '0.0'), (131, 'int', '2'), (147, 'int', '11'), (147, 'int', '2'), (147, 'int', '2'), (147, 'int', '7'), (148, 'float', '0.0'), (148, 'float', '0.05'), (151, 'int', '0'), (151, 'int', '0'), (151, 'int', '1'), (153, 'int', '0'), (153, 'int', '1'), (153, 'int', '3'), (155, 'float', '0.8'), (155, 'int', '0'), (156, 'int', '0'), (157, 'int', '1'), (158, 'int', '1'), (159, 'int', '0'), (159, 'int', '1'), (160, 'float', '0.3'), (164, 'int', '130'), (165, 'int', '2')]
def test_exact_numeric_literal_count(): assert len(ROWS)==70
def test_exact_numeric_literal_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_type_roots():
    assert dict(sorted(collections.Counter(r[1] for r in ROWS).items()))=={'float': 33, 'int': 37}
def test_exact_unique_zero_one_roots():
    assert len(set(VALUES))==26
    assert sum(1 for v in VALUES if v==0)==19
    assert sum(1 for v in VALUES if v==1)==8
def test_doc_numeric_literal_anchors_and_values():
    assert re.findall(r'(?i)numeric-literal\w*|numeric literal\w*',DOC)==[]
    assert re.findall(r'(?i)numeric\w*',DOC)==[]
    assert re.findall(r'(?i)literal\w*',DOC)==[]
    assert 'pid-compare numeric-literal' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
