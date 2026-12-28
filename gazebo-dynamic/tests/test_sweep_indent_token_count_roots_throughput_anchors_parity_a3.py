"""3381 sweep.py indent-token count/roots vs THROUGHPUT.md (static).
Text/tokenize only; target never imported/executed. INDENT width is
len of INDENT string with tabs expanded to 8; step is width minus
previous stack width; documented set is exact sweep indent-token anchors.
"""
import collections,io,pathlib,re,tokenize
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_bytes();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text()
TOKS=list(tokenize.tokenize(io.BytesIO(SRC).readline))
STACK=[0];ROWS=[];STEPS=[];MAXD=0;DEDROWS=[]
for _t in TOKS:
    if _t.type==tokenize.INDENT:
        _w=len(_t.string.expandtabs(8));STEPS.append(_w-STACK[-1]);STACK.append(_w);MAXD=max(MAXD,len(STACK)-1);ROWS.append((_t.start[0],_w))
    elif _t.type==tokenize.DEDENT:
        STACK.pop();DEDROWS.append(_t.start[0])
EXPECTED_ROWS=[(63, 4), (66, 8), (73, 4), (85, 4), (98, 8), (101, 8), (105, 8), (110, 8), (116, 4), (133, 8), (135, 12), (141, 8), (145, 12), (161, 12), (173, 8), (180, 4), (181, 8), (185, 8), (189, 8), (195, 8), (203, 4), (222, 8), (224, 8), (231, 4)]
EXPECTED_DEDROWS=[69, 72, 84, 99, 104, 109, 111, 114, 140, 140, 146, 162, 172, 174, 179, 184, 187, 193, 199, 202, 223, 227, 230, 232]
def test_exact_indent_token_counts():
    assert len(ROWS)==24
    assert len(DEDROWS)==24
    assert MAXD==3
    assert len(STACK)-1==0
def test_exact_indent_rows():
    assert ROWS==EXPECTED_ROWS
    assert DEDROWS==EXPECTED_DEDROWS
def test_exact_width_distribution_and_absent():
    dist=dict(sorted(collections.Counter(w for _,w in ROWS).items()))
    assert dist=={4: 7, 8: 14, 12: 3}
    assert len(dist)==3
    for w in [0, 2, 6, 10, 14, 16, 18, 20, 22, 24]: assert dist.get(w,0)==0
def test_exact_steps_tabs_and_absent():
    dist=dict(sorted(collections.Counter(STEPS).items()))
    assert dist=={4: 24}
    for s in [-8, -7, -6, -5, -4, -3, -2, -1, 0, 1, 2, 3, 5, 6, 7, 8, 9, 10, 11, 12]: assert dist.get(s,0)==0
    assert sum(1 for t in TOKS if t.type==tokenize.INDENT and chr(9) in t.string)==0
def test_doc_indent_token_anchors_and_values():
    assert re.findall(r'(?i)indent[-_ ]token\w*',DOC)==[]
    assert 'sweep indent-token' not in DOC.lower()
    assert re.findall(r'(?i)indent\w*',DOC)==[]
    assert 'MEASURED-VERIFIED 12/12' in DOC
    assert 'cycle 10.36 s/cube' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
