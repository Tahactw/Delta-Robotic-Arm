"""3076 pid_compare.py boolean-literal count/value roots vs PID.md (static).
AST/text only; target never imported/executed. Boolean literals are AST
Constant nodes whose value is bool (note bool is an int subclass, so the
isinstance check must precede any numeric check); documented set is exact
pid-compare boolean-literal anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
ROWS=sorted((x.lineno,x.col_offset,x.value) for x in ast.walk(TREE) if isinstance(x,ast.Constant) and isinstance(x.value,bool))
EXPECTED_ROWS=[(101, 35, True), (112, 39, True), (147, 59, True)]
def test_exact_boolean_literal_count(): assert len(ROWS)==3
def test_exact_boolean_literal_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_true_false_value_roots():
    assert sum(1 for _,_,v in ROWS if v is True)==3
    assert sum(1 for _,_,v in ROWS if v is False)==0
    assert [v for _,_,v in ROWS]==[True, True, True]
def test_boolean_literals_are_bool_not_int():
    assert all(type(v) is bool for _,_,v in ROWS)
    assert {type(v).__name__ for _,_,v in ROWS}=={'bool'} if ROWS else True
def test_doc_boolean_literal_anchors_and_values():
    assert re.findall(r'(?i)boolean-literal\w*|boolean literal\w*',DOC)==[]
    assert re.findall(r'(?i)\bboolean\w*',DOC)==[]
    assert 'pid-compare boolean-literal' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
