"""3380 seed_gate.py indent-token count/roots vs RUNBOOK.md (static).
Text/tokenize only; target never imported/executed. INDENT width is
len of INDENT string with tabs expanded to 8; step is width minus
previous stack width; documented set is exact seed-gate indent-token anchors.
"""
import collections,io,pathlib,re,tokenize
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_bytes();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text()
TOKS=list(tokenize.tokenize(io.BytesIO(SRC).readline))
STACK=[0];ROWS=[];STEPS=[];MAXD=0;DEDROWS=[]
for _t in TOKS:
    if _t.type==tokenize.INDENT:
        _w=len(_t.string.expandtabs(8));STEPS.append(_w-STACK[-1]);STACK.append(_w);MAXD=max(MAXD,len(STACK)-1);ROWS.append((_t.start[0],_w))
    elif _t.type==tokenize.DEDENT:
        STACK.pop();DEDROWS.append(_t.start[0])
EXPECTED_ROWS=[(71, 4), (76, 4), (90, 8), (95, 4), (103, 4), (105, 8), (110, 4), (113, 8), (115, 8), (117, 8), (119, 8), (122, 8), (127, 8), (129, 8), (130, 12), (135, 4), (136, 8), (138, 8), (140, 8), (145, 4), (148, 8), (152, 8), (153, 12), (156, 16), (159, 16), (161, 16), (167, 20), (169, 8), (171, 8), (177, 4), (200, 8), (202, 12), (209, 4), (210, 8), (212, 8), (217, 4), (230, 8), (239, 12), (258, 4), (259, 8), (264, 8), (266, 12), (273, 4), (277, 8), (279, 12), (284, 8), (285, 12), (288, 16), (290, 16), (321, 8), (334, 4), (336, 8), (338, 12), (340, 12), (342, 12), (344, 12), (346, 8), (351, 4), (379, 4), (381, 8), (390, 8), (391, 12), (394, 8), (397, 8), (405, 8), (408, 8), (411, 8), (417, 8), (422, 4)]
EXPECTED_DEDROWS=[74, 93, 93, 102, 106, 109, 114, 116, 118, 120, 123, 128, 131, 131, 134, 137, 139, 141, 144, 149, 157, 160, 168, 168, 168, 168, 170, 172, 176, 205, 205, 208, 211, 213, 216, 240, 240, 245, 263, 267, 272, 272, 281, 281, 289, 291, 293, 293, 329, 333, 339, 341, 343, 345, 345, 347, 350, 378, 382, 393, 393, 396, 399, 407, 410, 416, 418, 421, 423]
def test_exact_indent_token_counts():
    assert len(ROWS)==69
    assert len(DEDROWS)==69
    assert MAXD==5
    assert len(STACK)-1==0
def test_exact_indent_rows():
    assert ROWS==EXPECTED_ROWS
    assert DEDROWS==EXPECTED_DEDROWS
def test_exact_width_distribution_and_absent():
    dist=dict(sorted(collections.Counter(w for _,w in ROWS).items()))
    assert dist=={4: 16, 8: 35, 12: 12, 16: 5, 20: 1}
    assert len(dist)==5
    for w in [0, 2, 6, 10, 14, 18, 22, 24]: assert dist.get(w,0)==0
def test_exact_steps_tabs_and_absent():
    dist=dict(sorted(collections.Counter(STEPS).items()))
    assert dist=={4: 69}
    for s in [-8, -7, -6, -5, -4, -3, -2, -1, 0, 1, 2, 3, 5, 6, 7, 8, 9, 10, 11, 12]: assert dist.get(s,0)==0
    assert sum(1 for t in TOKS if t.type==tokenize.INDENT and chr(9) in t.string)==0
def test_doc_indent_token_anchors_and_values():
    assert re.findall(r'(?i)indent[-_ ]token\w*',DOC)==[]
    assert 'seed-gate indent-token' not in DOC.lower()
    assert re.findall(r'(?i)indent\w*',DOC)==[]
    assert '6/6 verified' in DOC
    assert '1.40 N·m' in DOC
    assert 'seed_gate' not in DOC
