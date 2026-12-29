"""3679 pid_compare.py ast-column col-offset/roots vs PID.md (static).
AST/text only; target never imported/executed. Positioned nodes are
those with col_offset; documented set is exact ast-column anchors.
"""
import ast,collections,pathlib,re,statistics
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text()
NODES=list(ast.walk(ast.parse(SRC)));POS=[x for x in NODES if hasattr(x,"col_offset")]
COLS=[x.col_offset for x in POS];ENDS=[x.end_col_offset for x in POS]
HIST=dict(sorted(collections.Counter(COLS).items()))
def test_exact_ast_column_counts():
    assert len(NODES)==1606
    assert len(POS)==999
    assert len(NODES)-len(POS)==607
    assert len(set(COLS))==69
    assert sum(COLS)==24047
    assert max(COLS)==76
    assert statistics.median(COLS)==21
    assert len(set(ENDS))==76
    assert max(ENDS)==78
def test_col_buckets_and_histogram():
    assert [sum(c==0 for c in COLS),sum(1<=c<=4 for c in COLS),sum(5<=c<=8 for c in COLS),sum(9<=c<=16 for c in COLS),sum(17<=c<=32 for c in COLS),sum(c>32 for c in COLS)]==[25, 95, 96, 194, 306, 283]
    assert HIST=={0: 25, 3: 2, 4: 93, 7: 4, 8: 92, 9: 13, 10: 10, 11: 22, 12: 58, 13: 18, 14: 24, 15: 21, 16: 28, 17: 19, 18: 9, 19: 21, 20: 33, 21: 12, 22: 10, 23: 22, 24: 21, 25: 17, 26: 29, 27: 18, 28: 12, 29: 23, 30: 20, 31: 24, 32: 16, 33: 19, 34: 17, 35: 22, 36: 12, 37: 8, 38: 11, 39: 19, 40: 8, 41: 11, 42: 10, 43: 10, 44: 4, 45: 8, 46: 10, 47: 12, 48: 10, 49: 7, 50: 4, 51: 2, 52: 11, 53: 7, 54: 4, 55: 2, 56: 7, 57: 5, 58: 4, 59: 4, 61: 8, 62: 7, 63: 1, 64: 1, 65: 1, 66: 4, 67: 5, 68: 1, 69: 1, 70: 2, 72: 2, 75: 1, 76: 1}
def test_max_col_roots_singletons_top():
    assert dict(sorted(collections.Counter(type(x).__name__ for x in POS if x.col_offset==max(COLS)).items()))=={'Name': 1}
    assert [k for k,v in HIST.items() if v==1]==[63, 64, 65, 68, 69, 75, 76]
    assert sorted(collections.Counter(COLS).items(),key=lambda kv:(-kv[1],kv[0]))[:10]==[(4, 93), (8, 92), (12, 58), (20, 33), (26, 29), (16, 28), (0, 25), (14, 24), (31, 24), (29, 23)]
def test_absent_cols_pinned_zero():
    for k in [1, 2, 5, 6, 60, 71, 73, 74]:
        assert HIST.get(k,0)==0
    assert HIST.get(77,0)==0
def test_doc_ast_column_anchors_and_values():
    assert re.findall(r"(?i)ast[-_ ]column\w*",DOC)==[]
    assert re.findall(r"(?i)col[-_ ]offset\w*",DOC)==[]
    assert re.findall(r"(?i)column\w*",DOC)==[]
    assert 'pid-compare ast-column' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
