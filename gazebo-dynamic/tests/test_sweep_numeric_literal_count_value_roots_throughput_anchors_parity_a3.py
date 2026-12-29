"""2988 sweep.py numeric-literal count/value roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Rows are AST Constant
int/float/complex excluding bool: (line,type,repr(value));
documented set is exact sweep numeric-literal anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.Constant) and isinstance(x.value,(int,float,complex)) and not isinstance(x.value,bool):
            rows.append((x.lineno,type(x.value).__name__,repr(x.value)))
    return sorted(rows)
ROWS=_rows();VALUES=[eval(r[2]) for r in ROWS]
EXPECTED_ROWS=[(52, 'int', '0'), (57, 'float', '0.1'), (57, 'float', '0.15'), (57, 'float', '0.2'), (58, 'int', '200'), (58, 'int', '350'), (58, 'int', '50'), (58, 'int', '500'), (59, 'float', '11.0'), (59, 'float', '4.6'), (59, 'float', '7.57'), (59, 'float', '9.0'), (64, 'int', '0'), (81, 'int', '0'), (114, 'int', '4'), (124, 'int', '1000'), (136, 'int', '300'), (137, 'int', '1'), (145, 'int', '1'), (173, 'int', '300'), (174, 'int', '1'), (199, 'int', '0'), (214, 'float', '11.0'), (215, 'int', '3'), (215, 'int', '4'), (215, 'int', '4'), (216, 'int', '7'), (217, 'int', '12'), (218, 'int', '1500')]
def test_exact_numeric_literal_count(): assert len(ROWS)==29
def test_exact_numeric_literal_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_type_roots():
    assert dict(sorted(collections.Counter(r[1] for r in ROWS).items()))=={'float': 8, 'int': 21}
def test_exact_unique_zero_one_roots():
    assert len(set(VALUES))==20
    assert sum(1 for v in VALUES if v==0)==4
    assert sum(1 for v in VALUES if v==1)==3
def test_doc_numeric_literal_anchors_and_values():
    assert re.findall(r'(?i)numeric-literal\w*|numeric literal\w*',DOC)==[]
    assert re.findall(r'(?i)numeric\w*',DOC)==[]
    assert re.findall(r'(?i)literal\w*',DOC)==[]
    assert 'sweep numeric-literal' not in DOC.lower()
    assert '12/12 verified' in DOC
    assert 'cycle 10.36 s/cube' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
