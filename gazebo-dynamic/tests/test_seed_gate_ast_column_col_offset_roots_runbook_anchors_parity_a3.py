"""3680 seed_gate.py ast-column col-offset/roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Positioned nodes are
those with col_offset; documented set is exact ast-column anchors.
"""
import ast,collections,pathlib,re,statistics
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text()
NODES=list(ast.walk(ast.parse(SRC)));POS=[x for x in NODES if hasattr(x,"col_offset")]
COLS=[x.col_offset for x in POS];ENDS=[x.end_col_offset for x in POS]
HIST=dict(sorted(collections.Counter(COLS).items()))
def test_exact_ast_column_counts():
    assert len(NODES)==3025
    assert len(POS)==2009
    assert len(NODES)-len(POS)==1016
    assert len(set(COLS))==96
    assert sum(COLS)==54572
    assert max(COLS)==108
    assert statistics.median(COLS)==22
    assert len(set(ENDS))==104
    assert max(ENDS)==112
def test_col_buckets_and_histogram():
    assert [sum(c==0 for c in COLS),sum(1<=c<=4 for c in COLS),sum(5<=c<=8 for c in COLS),sum(9<=c<=16 for c in COLS),sum(17<=c<=32 for c in COLS),sum(c>32 for c in COLS)]==[43, 269, 170, 385, 465, 677]
    assert HIST=={0: 43, 1: 2, 3: 2, 4: 265, 5: 2, 7: 36, 8: 132, 9: 13, 10: 22, 11: 66, 12: 88, 13: 30, 14: 64, 15: 47, 16: 55, 17: 26, 18: 22, 19: 27, 20: 27, 21: 24, 22: 22, 23: 36, 24: 61, 25: 37, 26: 36, 27: 33, 28: 20, 29: 24, 30: 19, 31: 18, 32: 33, 33: 21, 34: 28, 35: 19, 36: 27, 37: 16, 38: 35, 39: 25, 40: 11, 41: 19, 42: 23, 43: 19, 44: 16, 45: 18, 46: 22, 47: 13, 48: 16, 49: 14, 50: 11, 51: 17, 52: 13, 53: 14, 54: 12, 55: 18, 56: 19, 57: 9, 58: 12, 59: 16, 60: 10, 61: 3, 62: 8, 63: 17, 64: 10, 65: 6, 66: 12, 67: 2, 68: 7, 69: 6, 70: 8, 71: 5, 72: 5, 73: 5, 74: 5, 75: 7, 76: 5, 77: 7, 78: 5, 79: 6, 80: 6, 81: 5, 82: 2, 83: 2, 84: 3, 85: 2, 86: 3, 87: 3, 88: 6, 89: 4, 91: 4, 93: 4, 95: 3, 96: 1, 97: 2, 99: 3, 101: 1, 108: 1}
def test_max_col_roots_singletons_top():
    assert dict(sorted(collections.Counter(type(x).__name__ for x in POS if x.col_offset==max(COLS)).items()))=={'Constant': 1}
    assert [k for k,v in HIST.items() if v==1]==[96, 101, 108]
    assert sorted(collections.Counter(COLS).items(),key=lambda kv:(-kv[1],kv[0]))[:10]==[(4, 265), (8, 132), (12, 88), (11, 66), (14, 64), (24, 61), (16, 55), (15, 47), (0, 43), (25, 37)]
def test_absent_cols_pinned_zero():
    for k in [2, 6, 90, 92, 94, 98, 100, 102, 103, 104, 105, 106, 107]:
        assert HIST.get(k,0)==0
    assert HIST.get(109,0)==0
def test_doc_ast_column_anchors_and_values():
    assert re.findall(r"(?i)ast[-_ ]column\w*",DOC)==[]
    assert re.findall(r"(?i)col[-_ ]offset\w*",DOC)==[]
    assert re.findall(r"(?i)column\w*",DOC)==[]
    assert 'seed_gate' not in DOC
    assert '6/6 verified' in DOC
    assert '1.40' in DOC
