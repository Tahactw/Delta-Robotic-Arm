"""3711 sweep.py ast-width col-span/roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Width = end_col_offset -
col_offset for single-line positioned nodes; documented set is exact
ast-width anchors.
"""
import ast,collections,pathlib,re,statistics
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text()
NODES=list(ast.walk(ast.parse(SRC)));POS=[x for x in NODES if hasattr(x,"col_offset")]
SINGLE=[x for x in POS if x.end_lineno==x.lineno];W=[x.end_col_offset-x.col_offset for x in SINGLE]
HIST=dict(sorted(collections.Counter(W).items()))
def test_exact_ast_width_counts():
    assert len(NODES)==1387
    assert len(POS)==928
    assert len(NODES)-len(POS)==459
    assert len(SINGLE)==843
    assert len(POS)-len(SINGLE)==85
    assert len(set(W))==61
    assert sum(W)==10404
    assert max(W)==66
    assert statistics.median(W)==8
def test_width_buckets_and_histogram():
    assert [sum(x==0 for x in W),sum(1<=x<=4 for x in W),sum(5<=x<=8 for x in W),sum(9<=x<=16 for x in W),sum(17<=x<=32 for x in W),sum(x>32 for x in W)]==[0, 278, 164, 211, 114, 76]
    assert HIST=={1: 33, 2: 57, 3: 74, 4: 114, 5: 35, 6: 42, 7: 34, 8: 53, 9: 48, 10: 42, 11: 23, 12: 23, 13: 18, 14: 15, 15: 32, 16: 10, 17: 13, 18: 14, 19: 17, 20: 11, 21: 7, 22: 14, 23: 5, 24: 3, 25: 5, 26: 5, 27: 2, 28: 4, 29: 5, 30: 6, 31: 2, 32: 1, 33: 3, 34: 2, 35: 3, 36: 3, 37: 2, 38: 4, 39: 1, 40: 4, 41: 3, 42: 6, 43: 4, 44: 1, 45: 4, 46: 4, 48: 5, 49: 1, 50: 4, 51: 1, 52: 2, 53: 2, 54: 2, 55: 3, 57: 2, 59: 1, 60: 1, 61: 1, 62: 2, 64: 2, 66: 3}
def test_max_width_roots_singletons_top():
    assert dict(sorted(collections.Counter(type(x).__name__ for x in SINGLE if x.end_col_offset-x.col_offset==max(W)).items()))=={'Assign': 1, 'Call': 1, 'Expr': 1}
    assert [k for k,v in HIST.items() if v==1]==[32, 39, 44, 49, 51, 59, 60, 61]
    assert sorted(collections.Counter(W).items(),key=lambda kv:(-kv[1],kv[0]))[:10]==[(4, 114), (3, 74), (2, 57), (8, 53), (9, 48), (6, 42), (10, 42), (5, 35), (7, 34), (1, 33)]
def test_absent_widths_pinned_zero():
    for k in [0, 47, 56, 58, 63, 65, 67]:
        assert HIST.get(k,0)==0
def test_doc_ast_width_anchors_and_values():
    assert re.findall(r"(?i)ast[-_ ]width\w*",DOC)==[]
    assert re.findall(r"(?i)col[-_ ]span\w*",DOC)==[]
    assert re.findall(r"(?i)width\w*",DOC)==[]
    assert 'sweep ast-width' not in DOC.lower()
    assert '12/12 verified' in DOC
    assert 'cycle 10.36 s/cube' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
