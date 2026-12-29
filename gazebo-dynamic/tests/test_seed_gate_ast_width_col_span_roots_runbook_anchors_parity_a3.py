"""3710 seed_gate.py ast-width col-span/roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Width = end_col_offset -
col_offset for single-line positioned nodes; documented set is exact
ast-width anchors.
"""
import ast,collections,pathlib,re,statistics
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text()
NODES=list(ast.walk(ast.parse(SRC)));POS=[x for x in NODES if hasattr(x,"col_offset")]
SINGLE=[x for x in POS if x.end_lineno==x.lineno];W=[x.end_col_offset-x.col_offset for x in SINGLE]
HIST=dict(sorted(collections.Counter(W).items()))
def test_exact_ast_width_counts():
    assert len(NODES)==3025
    assert len(POS)==2009
    assert len(NODES)-len(POS)==1016
    assert len(SINGLE)==1890
    assert len(POS)-len(SINGLE)==119
    assert len(set(W))==94
    assert sum(W)==32505
    assert max(W)==104
    assert statistics.median(W)==9.0
def test_width_buckets_and_histogram():
    assert [sum(x==0 for x in W),sum(1<=x<=4 for x in W),sum(5<=x<=8 for x in W),sum(9<=x<=16 for x in W),sum(17<=x<=32 for x in W),sum(x>32 for x in W)]==[0, 469, 395, 439, 296, 291]
    assert HIST=={1: 110, 2: 29, 3: 139, 4: 191, 5: 130, 6: 125, 7: 62, 8: 78, 9: 107, 10: 88, 11: 37, 12: 63, 13: 34, 14: 45, 15: 34, 16: 31, 17: 17, 18: 27, 19: 26, 20: 16, 21: 16, 22: 27, 23: 27, 24: 22, 25: 11, 26: 17, 27: 13, 28: 8, 29: 26, 30: 14, 31: 14, 32: 15, 33: 9, 34: 11, 35: 6, 36: 13, 37: 10, 38: 8, 39: 8, 40: 6, 41: 8, 42: 6, 43: 6, 44: 6, 45: 5, 46: 6, 47: 9, 48: 2, 49: 6, 50: 11, 51: 5, 52: 5, 53: 6, 54: 6, 55: 1, 56: 5, 57: 2, 58: 5, 59: 4, 60: 2, 61: 2, 62: 4, 63: 5, 64: 4, 65: 2, 66: 7, 67: 2, 68: 4, 69: 12, 70: 4, 71: 7, 72: 2, 73: 2, 74: 4, 75: 3, 76: 3, 78: 2, 79: 4, 80: 4, 81: 1, 82: 2, 84: 3, 85: 4, 86: 2, 87: 2, 88: 2, 91: 2, 93: 5, 97: 4, 98: 2, 99: 2, 100: 2, 101: 2, 104: 2}
def test_max_width_roots_singletons_top():
    assert dict(sorted(collections.Counter(type(x).__name__ for x in SINGLE if x.end_col_offset-x.col_offset==max(W)).items()))=={'Call': 1, 'Expr': 1}
    assert [k for k,v in HIST.items() if v==1]==[55, 81]
    assert sorted(collections.Counter(W).items(),key=lambda kv:(-kv[1],kv[0]))[:10]==[(4, 191), (3, 139), (5, 130), (6, 125), (1, 110), (9, 107), (10, 88), (8, 78), (12, 63), (7, 62)]
def test_absent_widths_pinned_zero():
    for k in [0, 77, 83, 89, 90, 92, 94, 95, 96, 102, 103, 105]:
        assert HIST.get(k,0)==0
def test_doc_ast_width_anchors_and_values():
    assert re.findall(r"(?i)ast[-_ ]width\w*",DOC)==[]
    assert re.findall(r"(?i)col[-_ ]span\w*",DOC)==[]
    assert re.findall(r"(?i)width\w*",DOC)==[]
    assert 'seed-gate ast-width' not in DOC.lower()
    assert 'seed_gate' not in DOC
    assert '1.40' in DOC
    assert '6/6 verified' in DOC
