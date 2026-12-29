"""3410 seed_gate.py newline-token count/roots vs RUNBOOK.md (static).
Text/tokenize only; target never imported/executed. NEWLINE is logical-line
ending, NL is non-logical; NL class by physical line blank/comment-only/
continuation; documented set is exact newline-token anchors.
"""
import collections,io,pathlib,re,tokenize
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_bytes();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text()
LINES=SRC.decode().splitlines();TOKS=list(tokenize.tokenize(io.BytesIO(SRC).readline))
NEW=[t for t in TOKS if t.type==tokenize.NEWLINE];NLT=[t for t in TOKS if t.type==tokenize.NL]
def _cls(t):
    s=LINES[t.start[0]-1].strip() if t.start[0]<=len(LINES) else ""
    return "blank" if not s else "comment-only" if s.startswith("#") else "continuation"
ROWS=[(t.start[0],_cls(t)) for t in NLT]
EXPECTED_NEW_LINES=[46, 48, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 61, 62, 63, 64, 65, 66, 67, 70, 71, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83, 84, 85, 86, 88, 89, 90, 93, 94, 95, 96, 97, 98, 99, 102, 103, 104, 105, 106, 109, 110, 111, 112, 113, 114, 115, 116, 117, 118, 119, 120, 121, 122, 123, 124, 125, 126, 127, 128, 129, 130, 131, 134, 135, 136, 137, 138, 139, 140, 141, 144, 145, 146, 147, 148, 149, 150, 151, 152, 153, 154, 155, 156, 157, 158, 159, 160, 161, 165, 166, 167, 168, 169, 170, 171, 172, 173, 176, 177, 180, 192, 198, 199, 200, 201, 204, 205, 208, 209, 210, 211, 212, 213, 216, 223, 227, 228, 229, 237, 238, 239, 240, 241, 242, 257, 258, 261, 262, 263, 264, 265, 266, 269, 272, 273, 274, 276, 277, 278, 279, 281, 283, 284, 285, 286, 287, 288, 289, 290, 291, 293, 294, 295, 296, 297, 298, 299, 300, 302, 303, 304, 305, 306, 307, 308, 309, 310, 311, 312, 313, 314, 315, 316, 317, 320, 321, 322, 323, 324, 325, 326, 327, 329, 330, 333, 334, 335, 336, 337, 338, 339, 340, 341, 342, 343, 344, 345, 346, 347, 350, 351, 357, 359, 360, 361, 362, 365, 368, 371, 374, 375, 378, 379, 380, 381, 388, 389, 390, 391, 392, 393, 394, 395, 396, 397, 398, 403, 404, 405, 406, 407, 408, 409, 410, 415, 416, 417, 418, 421, 422]
EXPECTED_NL_ROWS=[(1, 'comment-only'), (47, 'blank'), (49, 'blank'), (60, 'blank'), (68, 'blank'), (69, 'blank'), (72, 'blank'), (73, 'blank'), (87, 'blank'), (91, 'blank'), (92, 'blank'), (100, 'blank'), (101, 'blank'), (107, 'blank'), (108, 'blank'), (132, 'blank'), (133, 'blank'), (142, 'blank'), (143, 'blank'), (162, 'continuation'), (163, 'continuation'), (164, 'continuation'), (174, 'blank'), (175, 'blank'), (178, 'continuation'), (179, 'continuation'), (181, 'continuation'), (182, 'continuation'), (183, 'continuation'), (184, 'continuation'), (185, 'continuation'), (186, 'continuation'), (187, 'continuation'), (188, 'continuation'), (189, 'continuation'), (190, 'continuation'), (191, 'continuation'), (193, 'continuation'), (194, 'continuation'), (195, 'continuation'), (196, 'continuation'), (197, 'continuation'), (202, 'continuation'), (203, 'continuation'), (206, 'blank'), (207, 'blank'), (214, 'blank'), (215, 'blank'), (217, 'continuation'), (218, 'continuation'), (219, 'continuation'), (220, 'continuation'), (221, 'continuation'), (222, 'continuation'), (224, 'continuation'), (225, 'continuation'), (226, 'continuation'), (230, 'continuation'), (231, 'continuation'), (232, 'continuation'), (233, 'continuation'), (234, 'continuation'), (235, 'continuation'), (236, 'continuation'), (243, 'blank'), (244, 'blank'), (245, 'continuation'), (246, 'continuation'), (247, 'continuation'), (248, 'continuation'), (249, 'continuation'), (250, 'continuation'), (251, 'continuation'), (252, 'continuation'), (253, 'continuation'), (254, 'continuation'), (255, 'continuation'), (256, 'continuation'), (259, 'continuation'), (260, 'continuation'), (267, 'continuation'), (268, 'continuation'), (270, 'blank'), (271, 'blank'), (275, 'blank'), (280, 'blank'), (282, 'blank'), (292, 'blank'), (301, 'comment-only'), (318, 'blank'), (319, 'comment-only'), (328, 'blank'), (331, 'blank'), (332, 'blank'), (348, 'blank'), (349, 'blank'), (352, 'continuation'), (353, 'continuation'), (354, 'continuation'), (355, 'continuation'), (356, 'continuation'), (358, 'continuation'), (363, 'continuation'), (364, 'continuation'), (366, 'continuation'), (367, 'continuation'), (369, 'continuation'), (370, 'continuation'), (372, 'continuation'), (373, 'continuation'), (376, 'blank'), (377, 'blank'), (382, 'continuation'), (383, 'continuation'), (384, 'continuation'), (385, 'continuation'), (386, 'continuation'), (387, 'continuation'), (399, 'continuation'), (400, 'continuation'), (401, 'continuation'), (402, 'continuation'), (411, 'continuation'), (412, 'continuation'), (413, 'continuation'), (414, 'continuation'), (419, 'blank'), (420, 'blank')]
def test_exact_newline_token_counts():
    assert len(NEW)==250
    assert len(NLT)==128
    assert len(NEW)+len(NLT)==378
def test_exact_newline_rows():
    assert [t.start[0] for t in NEW]==EXPECTED_NEW_LINES
    assert ROWS==EXPECTED_NL_ROWS
def test_exact_nl_class_distribution_and_absent():
    dist=dict(sorted(collections.Counter(c for _,c in ROWS).items()))
    assert dist=={'blank': 42, 'comment-only': 3, 'continuation': 83}
    for k in ["blank","comment-only","continuation"]:
        assert dist.get(k,0)=={'comment-only': 3, 'blank': 42, 'continuation': 83}.get(k,0)
def test_exact_strings_and_absent_classes():
    assert dict(collections.Counter(t.string for t in NEW))=={chr(10): 250}
    assert dict(collections.Counter(t.string for t in NLT))=={chr(10): 128}
    assert sum(1 for t in NEW if t.string=="")==0
    assert sum(1 for t in NEW+NLT if chr(13) in t.string)==0
    assert sum(1 for t in NEW+NLT if t.string not in (chr(10),""))==0
def test_doc_newline_token_anchors_and_values():
    assert re.findall(r'(?i)newline[-_ ]token\w*',DOC)==[]
    assert re.findall(r'(?i)newline\w*',DOC)==[]
    assert 'seed-gate newline-token' not in DOC.lower()
    assert '6/6 verified' in DOC
    assert '1.40 N·m' in DOC
    assert 'seed_gate' not in DOC
