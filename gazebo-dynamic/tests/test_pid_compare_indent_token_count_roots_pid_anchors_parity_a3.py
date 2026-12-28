"""3379 pid_compare.py indent-token count/roots vs PID.md (static).
Text/tokenize only; target never imported/executed. INDENT width is
len of INDENT string with tabs expanded to 8; step is width minus
previous stack width; documented set is exact pid-compare indent-token anchors.
"""
import collections,io,pathlib,re,tokenize
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_bytes();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text()
TOKS=list(tokenize.tokenize(io.BytesIO(SRC).readline))
STACK=[0];ROWS=[];STEPS=[];MAXD=0;DEDROWS=[]
for _t in TOKS:
    if _t.type==tokenize.INDENT:
        _w=len(_t.string.expandtabs(8));STEPS.append(_w-STACK[-1]);STACK.append(_w);MAXD=max(MAXD,len(STACK)-1);ROWS.append((_t.start[0],_w))
    elif _t.type==tokenize.DEDENT:
        STACK.pop();DEDROWS.append(_t.start[0])
EXPECTED_ROWS=[(34, 4), (44, 4), (51, 8), (82, 4), (83, 8), (85, 8), (87, 12), (107, 4), (116, 8), (117, 12), (123, 8), (131, 8), (134, 8), (139, 12), (149, 8), (150, 12), (160, 12), (169, 4)]
EXPECTED_DEDROWS=[43, 62, 81, 84, 88, 101, 106, 119, 119, 126, 132, 144, 144, 155, 161, 161, 168, 170]
def test_exact_indent_token_counts():
    assert len(ROWS)==18
    assert len(DEDROWS)==18
    assert MAXD==3
    assert len(STACK)-1==0
def test_exact_indent_rows():
    assert ROWS==EXPECTED_ROWS
    assert DEDROWS==EXPECTED_DEDROWS
def test_exact_width_distribution_and_absent():
    dist=dict(sorted(collections.Counter(w for _,w in ROWS).items()))
    assert dist=={4: 5, 8: 8, 12: 5}
    assert len(dist)==3
    for w in [0, 2, 6, 10, 14, 16, 18, 20, 22, 24]: assert dist.get(w,0)==0
def test_exact_steps_tabs_and_absent():
    dist=dict(sorted(collections.Counter(STEPS).items()))
    assert dist=={4: 18}
    for s in [-8, -7, -6, -5, -4, -3, -2, -1, 0, 1, 2, 3, 5, 6, 7, 8, 9, 10, 11, 12]: assert dist.get(s,0)==0
    assert sum(1 for t in TOKS if t.type==tokenize.INDENT and chr(9) in t.string)==0
def test_doc_indent_token_anchors_and_values():
    assert re.findall(r'(?i)indent[-_ ]token\w*',DOC)==[]
    assert 'pid-compare indent-token' not in DOC.lower()
    assert re.findall(r'(?i)indent\w*',DOC)==[]
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
