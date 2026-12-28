"""3078 sweep.py boolean-literal count/value roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Boolean literals are AST
Constant nodes whose value is bool (note bool is an int subclass, so the
isinstance check must precede any numeric check); documented set is exact
sweep boolean-literal anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
ROWS=sorted((x.lineno,x.col_offset,x.value) for x in ast.walk(TREE) if isinstance(x,ast.Constant) and isinstance(x.value,bool))
EXPECTED_ROWS=[(63, 65, True), (115, 20, False), (138, 29, True), (142, 60, True), (148, 48, True), (149, 38, True), (149, 49, True), (151, 48, True), (152, 38, True), (152, 49, True), (156, 48, True), (157, 38, True), (157, 49, True), (175, 21, True)]
def test_exact_boolean_literal_count(): assert len(ROWS)==14
def test_exact_boolean_literal_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_true_false_value_roots():
    assert sum(1 for _,_,v in ROWS if v is True)==13
    assert sum(1 for _,_,v in ROWS if v is False)==1
    assert [v for _,_,v in ROWS]==[True, False, True, True, True, True, True, True, True, True, True, True, True, True]
def test_boolean_literals_are_bool_not_int():
    assert all(type(v) is bool for _,_,v in ROWS)
    assert {type(v).__name__ for _,_,v in ROWS}=={'bool'} if ROWS else True
def test_doc_boolean_literal_anchors_and_values():
    assert re.findall(r'(?i)boolean-literal\w*|boolean literal\w*',DOC)==[]
    assert re.findall(r'(?i)\bboolean\w*',DOC)==[]
    assert 'sweep boolean-literal' not in DOC.lower()
    assert '12/12' in DOC
    assert '10.36' in DOC
    assert '0.79%' in DOC
    assert '13.0' in DOC
