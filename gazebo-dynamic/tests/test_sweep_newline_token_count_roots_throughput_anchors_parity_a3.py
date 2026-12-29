"""3411 sweep.py newline-token count/roots vs THROUGHPUT.md (static).
Text/tokenize only; target never imported/executed. NEWLINE is logical-line
ending, NL is non-logical; NL class by physical line blank/comment-only/
continuation; documented set is exact newline-token anchors.
"""
import collections,io,pathlib,re,tokenize
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_bytes();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text()
LINES=SRC.decode().splitlines();TOKS=list(tokenize.tokenize(io.BytesIO(SRC).readline))
NEW=[t for t in TOKS if t.type==tokenize.NEWLINE];NLT=[t for t in TOKS if t.type==tokenize.NL]
def _cls(t):
    s=LINES[t.start[0]-1].strip() if t.start[0]<=len(LINES) else ""
    return "blank" if not s else "comment-only" if s.startswith("#") else "continuation"
ROWS=[(t.start[0],_cls(t)) for t in NLT]
EXPECTED_NEW_LINES=[42, 43, 44, 45, 46, 47, 48, 49, 50, 52, 53, 54, 56, 57, 58, 59, 62, 63, 64, 65, 66, 67, 68, 69, 72, 74, 75, 76, 80, 81, 84, 94, 95, 96, 97, 98, 99, 100, 103, 104, 108, 109, 110, 111, 115, 120, 121, 122, 130, 131, 132, 133, 134, 137, 138, 139, 140, 141, 142, 144, 145, 149, 152, 158, 160, 161, 164, 171, 172, 173, 174, 175, 176, 179, 180, 181, 183, 184, 186, 187, 188, 191, 192, 193, 194, 197, 198, 199, 202, 203, 204, 205, 210, 213, 214, 215, 216, 217, 218, 219, 220, 221, 222, 223, 226, 227, 230, 231]
EXPECTED_NL_ROWS=[(1, 'comment-only'), (51, 'blank'), (55, 'blank'), (60, 'blank'), (61, 'blank'), (70, 'blank'), (71, 'blank'), (73, 'continuation'), (77, 'continuation'), (78, 'continuation'), (79, 'continuation'), (82, 'blank'), (83, 'blank'), (101, 'continuation'), (102, 'continuation'), (105, 'continuation'), (106, 'continuation'), (107, 'continuation'), (112, 'blank'), (113, 'blank'), (114, 'continuation'), (116, 'continuation'), (117, 'continuation'), (118, 'continuation'), (119, 'continuation'), (123, 'continuation'), (124, 'continuation'), (125, 'continuation'), (126, 'continuation'), (127, 'continuation'), (128, 'continuation'), (129, 'continuation'), (135, 'continuation'), (136, 'continuation'), (143, 'continuation'), (146, 'continuation'), (147, 'continuation'), (148, 'continuation'), (150, 'continuation'), (151, 'continuation'), (153, 'continuation'), (154, 'continuation'), (155, 'continuation'), (156, 'continuation'), (157, 'continuation'), (159, 'continuation'), (162, 'continuation'), (163, 'continuation'), (165, 'continuation'), (166, 'continuation'), (167, 'continuation'), (168, 'continuation'), (169, 'continuation'), (170, 'continuation'), (177, 'blank'), (178, 'blank'), (182, 'continuation'), (185, 'continuation'), (189, 'continuation'), (190, 'continuation'), (195, 'continuation'), (196, 'continuation'), (200, 'blank'), (201, 'blank'), (206, 'continuation'), (207, 'continuation'), (208, 'continuation'), (209, 'continuation'), (211, 'continuation'), (212, 'continuation'), (224, 'continuation'), (225, 'continuation'), (228, 'blank'), (229, 'blank')]
def test_exact_newline_token_counts():
    assert len(NEW)==108
    assert len(NLT)==74
    assert len(NEW)+len(NLT)==182
def test_exact_newline_rows():
    assert [t.start[0] for t in NEW]==EXPECTED_NEW_LINES
    assert ROWS==EXPECTED_NL_ROWS
def test_exact_nl_class_distribution_and_absent():
    dist=dict(sorted(collections.Counter(c for _,c in ROWS).items()))
    assert dist=={'blank': 16, 'comment-only': 1, 'continuation': 57}
    for k in ["blank","comment-only","continuation"]:
        assert dist.get(k,0)=={'comment-only': 1, 'blank': 16, 'continuation': 57}.get(k,0)
def test_exact_strings_and_absent_classes():
    assert dict(collections.Counter(t.string for t in NEW))=={chr(10): 108}
    assert dict(collections.Counter(t.string for t in NLT))=={chr(10): 74}
    assert sum(1 for t in NEW if t.string=="")==0
    assert sum(1 for t in NEW+NLT if chr(13) in t.string)==0
    assert sum(1 for t in NEW+NLT if t.string not in (chr(10),""))==0
def test_doc_newline_token_anchors_and_values():
    assert re.findall(r'(?i)newline[-_ ]token\w*',DOC)==[]
    assert re.findall(r'(?i)newline\w*',DOC)==[]
    assert 'sweep newline-token' not in DOC.lower()
    assert 'MEASURED-VERIFIED 12/12' in DOC
    assert 'cycle 10.36 s/cube' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
