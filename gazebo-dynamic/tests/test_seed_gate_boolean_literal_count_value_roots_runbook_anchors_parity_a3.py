"""3077 seed_gate.py boolean-literal count/value roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Boolean literals are AST
Constant nodes whose value is bool (note bool is an int subclass, so the
isinstance check must precede any numeric check); documented set is exact
seed-gate boolean-literal anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
ROWS=sorted((x.lineno,x.col_offset,x.value) for x in ast.walk(TREE) if isinstance(x,ast.Constant) and isinstance(x.value,bool))
EXPECTED_ROWS=[(255, 25, True), (256, 22, True), (304, 37, False), (306, 34, False)]
def test_exact_boolean_literal_count(): assert len(ROWS)==4
def test_exact_boolean_literal_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_true_false_value_roots():
    assert sum(1 for _,_,v in ROWS if v is True)==2
    assert sum(1 for _,_,v in ROWS if v is False)==2
    assert [v for _,_,v in ROWS]==[True, True, False, False]
def test_boolean_literals_are_bool_not_int():
    assert all(type(v) is bool for _,_,v in ROWS)
    assert {type(v).__name__ for _,_,v in ROWS}=={'bool'} if ROWS else True
def test_doc_boolean_literal_anchors_and_values():
    assert re.findall(r'(?i)boolean-literal\w*|boolean literal\w*',DOC)==[]
    assert re.findall(r'(?i)\bboolean\w*',DOC)==[]
    assert 'seed-gate boolean-literal' not in DOC.lower()
    assert '6/6 verified' in DOC
    assert '1.40' in DOC
    assert 'seed_gate' not in DOC
