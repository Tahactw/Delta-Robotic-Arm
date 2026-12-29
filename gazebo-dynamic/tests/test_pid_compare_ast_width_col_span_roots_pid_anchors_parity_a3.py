"""3709 pid_compare.py ast-width col-span/roots vs PID.md (static).
AST/text only; target never imported/executed. Width = end_col_offset -
col_offset for single-line positioned nodes; documented set is exact
ast-width anchors.
"""
import ast,collections,pathlib,re,statistics
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text()
NODES=list(ast.walk(ast.parse(SRC)));POS=[x for x in NODES if hasattr(x,"col_offset")]
SINGLE=[x for x in POS if x.end_lineno==x.lineno];W=[x.end_col_offset-x.col_offset for x in SINGLE]
HIST=dict(sorted(collections.Counter(W).items()))
def test_exact_ast_width_counts():
    assert len(NODES)==1606
    assert len(POS)==999
    assert len(NODES)-len(POS)==607
    assert len(SINGLE)==926
    assert len(POS)-len(SINGLE)==73
    assert len(set(W))==61
    assert sum(W)==10455
    assert max(W)==70
    assert statistics.median(W)==6.5
def test_width_buckets_and_histogram():
    assert [sum(x==0 for x in W),sum(1<=x<=4 for x in W),sum(5<=x<=8 for x in W),sum(9<=x<=16 for x in W),sum(17<=x<=32 for x in W),sum(x>32 for x in W)]==[0, 397, 138, 199, 121, 71]
    assert HIST=={1: 132, 2: 54, 3: 110, 4: 101, 5: 38, 6: 28, 7: 41, 8: 31, 9: 29, 10: 28, 11: 26, 12: 37, 13: 14, 14: 15, 15: 28, 16: 22, 17: 16, 18: 10, 19: 5, 20: 12, 21: 10, 22: 11, 23: 7, 24: 7, 25: 6, 26: 6, 27: 4, 28: 2, 29: 3, 30: 8, 31: 6, 32: 8, 33: 2, 34: 4, 35: 3, 36: 2, 38: 5, 39: 4, 40: 3, 41: 4, 42: 1, 44: 3, 45: 6, 46: 3, 47: 7, 48: 1, 49: 1, 50: 1, 51: 2, 52: 2, 55: 1, 56: 1, 57: 2, 60: 1, 61: 1, 62: 1, 63: 1, 65: 4, 67: 2, 69: 2, 70: 1}
def test_max_width_roots_singletons_top():
    assert dict(sorted(collections.Counter(type(x).__name__ for x in SINGLE if x.end_col_offset-x.col_offset==max(W)).items()))=={'ImportFrom': 1}
    assert [k for k,v in HIST.items() if v==1]==[42, 48, 49, 50, 55, 56, 60, 61, 62, 63, 70]
    assert sorted(collections.Counter(W).items(),key=lambda kv:(-kv[1],kv[0]))[:10]==[(1, 132), (3, 110), (4, 101), (2, 54), (7, 41), (5, 38), (12, 37), (8, 31), (9, 29), (6, 28)]
def test_absent_widths_pinned_zero():
    for k in [0, 37, 43, 53, 54, 58, 59, 64, 66, 68, 71]:
        assert HIST.get(k,0)==0
def test_doc_ast_width_anchors_and_values():
    assert re.findall(r"(?i)ast[-_ ]width\w*",DOC)==[]
    assert re.findall(r"(?i)col[-_ ]span\w*",DOC)==[]
    assert re.findall(r"(?i)width\w*",DOC)==[]
    assert 'pid-compare ast-width' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
