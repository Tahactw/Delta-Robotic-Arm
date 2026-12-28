"""3409 pid_compare.py newline-token count/roots vs PID.md (static).
Text/tokenize only; target never imported/executed. NEWLINE is logical-line
ending, NL is non-logical; NL class by physical line blank/comment-only/
continuation; documented set is exact newline-token anchors.
"""
import collections,io,pathlib,re,tokenize
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_bytes();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text()
LINES=SRC.decode().splitlines();TOKS=list(tokenize.tokenize(io.BytesIO(SRC).readline))
NEW=[t for t in TOKS if t.type==tokenize.NEWLINE];NLT=[t for t in TOKS if t.type==tokenize.NL]
def _cls(t):
    s=LINES[t.start[0]-1].strip() if t.start[0]<=len(LINES) else ""
    return "blank" if not s else "comment-only" if s.startswith("#") else "continuation"
ROWS=[(t.start[0],_cls(t)) for t in NLT]
EXPECTED_NEW_LINES=[22, 23, 24, 25, 27, 28, 29, 30, 33, 34, 35, 37, 39, 40, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 56, 57, 59, 60, 61, 62, 64, 65, 78, 81, 82, 83, 84, 85, 86, 87, 88, 89, 100, 103, 106, 107, 109, 110, 111, 112, 114, 115, 116, 117, 118, 120, 121, 122, 123, 124, 129, 130, 131, 133, 134, 137, 138, 142, 144, 145, 146, 147, 148, 149, 150, 152, 154, 155, 156, 157, 158, 159, 160, 162, 163, 164, 165, 168, 169]
EXPECTED_NL_ROWS=[(26, 'blank'), (31, 'blank'), (32, 'blank'), (36, 'continuation'), (38, 'continuation'), (41, 'blank'), (42, 'blank'), (55, 'continuation'), (58, 'continuation'), (63, 'continuation'), (66, 'continuation'), (67, 'continuation'), (68, 'continuation'), (69, 'continuation'), (70, 'continuation'), (71, 'continuation'), (72, 'continuation'), (73, 'continuation'), (74, 'continuation'), (75, 'continuation'), (76, 'continuation'), (77, 'continuation'), (79, 'blank'), (80, 'blank'), (90, 'continuation'), (91, 'continuation'), (92, 'continuation'), (93, 'continuation'), (94, 'continuation'), (95, 'continuation'), (96, 'continuation'), (97, 'continuation'), (98, 'continuation'), (99, 'continuation'), (101, 'continuation'), (102, 'continuation'), (104, 'blank'), (105, 'blank'), (108, 'continuation'), (113, 'blank'), (119, 'continuation'), (125, 'blank'), (126, 'continuation'), (127, 'continuation'), (128, 'continuation'), (132, 'continuation'), (135, 'continuation'), (136, 'continuation'), (139, 'continuation'), (140, 'continuation'), (141, 'continuation'), (143, 'blank'), (151, 'continuation'), (153, 'continuation'), (161, 'continuation'), (166, 'blank'), (167, 'blank')]
def test_exact_newline_token_counts():
    assert len(NEW)==91
    assert len(NLT)==57
    assert len(NEW)+len(NLT)==148
def test_exact_newline_rows():
    assert [t.start[0] for t in NEW]==EXPECTED_NEW_LINES
    assert ROWS==EXPECTED_NL_ROWS
def test_exact_nl_class_distribution_and_absent():
    dist=dict(sorted(collections.Counter(c for _,c in ROWS).items()))
    assert dist=={'blank': 14, 'continuation': 43}
    for k in ["blank","comment-only","continuation"]:
        assert dist.get(k,0)=={'blank': 14, 'continuation': 43}.get(k,0)
def test_exact_strings_and_absent_classes():
    assert dict(collections.Counter(t.string for t in NEW))=={chr(10): 91}
    assert dict(collections.Counter(t.string for t in NLT))=={chr(10): 57}
    assert sum(1 for t in NEW if t.string=="")==0
    assert sum(1 for t in NEW+NLT if chr(13) in t.string)==0
    assert sum(1 for t in NEW+NLT if t.string not in (chr(10),""))==0
def test_doc_newline_token_anchors_and_values():
    assert re.findall(r'(?i)newline[-_ ]token\w*',DOC)==[]
    assert re.findall(r'(?i)newline\w*',DOC)==[]
    assert 'pid-compare newline-token' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
