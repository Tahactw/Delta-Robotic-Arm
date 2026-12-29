"""3681 sweep.py ast-column col-offset/roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Positioned nodes are
those with col_offset; documented set is exact ast-column anchors.
"""
import ast,collections,pathlib,re,statistics
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text()
NODES=list(ast.walk(ast.parse(SRC)));POS=[x for x in NODES if hasattr(x,"col_offset")]
COLS=[x.col_offset for x in POS];ENDS=[x.end_col_offset for x in POS]
HIST=dict(sorted(collections.Counter(COLS).items()))
def test_exact_ast_column_counts():
    assert len(NODES)==1387
    assert len(POS)==928
    assert len(NODES)-len(POS)==459
    assert len(set(COLS))==63
    assert sum(COLS)==20995
    assert max(COLS)==70
    assert statistics.median(COLS)==20.0
    assert len(set(ENDS))==73
    assert max(ENDS)==76
def test_col_buckets_and_histogram():
    assert [sum(c==0 for c in COLS),sum(1<=c<=4 for c in COLS),sum(5<=c<=8 for c in COLS),sum(9<=c<=16 for c in COLS),sum(17<=c<=32 for c in COLS),sum(c>32 for c in COLS)]==[32, 117, 116, 131, 257, 275]
    assert HIST=={0: 32, 3: 2, 4: 115, 7: 28, 8: 88, 9: 11, 10: 10, 11: 28, 12: 35, 13: 11, 14: 11, 15: 13, 16: 12, 17: 9, 18: 23, 19: 32, 20: 28, 21: 8, 22: 9, 23: 27, 24: 15, 25: 17, 26: 14, 27: 9, 28: 9, 29: 10, 30: 16, 31: 12, 32: 19, 33: 13, 34: 20, 35: 12, 36: 23, 37: 17, 38: 20, 39: 11, 40: 16, 41: 11, 42: 10, 43: 12, 44: 9, 45: 6, 46: 8, 47: 8, 48: 14, 49: 8, 50: 5, 51: 7, 52: 3, 53: 4, 54: 3, 55: 2, 56: 6, 57: 3, 58: 5, 59: 2, 60: 8, 61: 1, 62: 1, 64: 1, 65: 3, 66: 2, 70: 1}
def test_max_col_roots_singletons_top():
    assert dict(sorted(collections.Counter(type(x).__name__ for x in POS if x.col_offset==max(COLS)).items()))=={'Name': 1}
    assert [k for k,v in HIST.items() if v==1]==[61, 62, 64, 70]
    assert sorted(collections.Counter(COLS).items(),key=lambda kv:(-kv[1],kv[0]))[:10]==[(4, 115), (8, 88), (12, 35), (0, 32), (19, 32), (7, 28), (11, 28), (20, 28), (23, 27), (18, 23)]
def test_absent_cols_pinned_zero():
    for k in [1, 2, 5, 6, 63, 67, 68, 69]:
        assert HIST.get(k,0)==0
    assert HIST.get(71,0)==0
def test_doc_ast_column_anchors_and_values():
    assert re.findall(r"(?i)ast[-_ ]column\w*",DOC)==[]
    assert re.findall(r"(?i)col[-_ ]offset\w*",DOC)==[]
    assert re.findall(r"(?i)column\w*",DOC)==[]
    assert 'MEASURED-VERIFIED 12/12' in DOC
    assert 'cycle 10.36' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
