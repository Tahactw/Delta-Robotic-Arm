"""3196 pid_compare.py indent-level count/roots vs PID.md (static).
Text only; target never imported/executed. Indent level is leading
spaces on non-blank lines; documented set is exact pid-compare indent-level anchors.
"""
import collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text()
ROWS=[(i+1,len(line)-len(line.lstrip(" "))) for i,line in enumerate(SRC.splitlines()) if line.strip()]
EXPECTED_ROWS=[(1, 0), (3, 0), (4, 0), (6, 0), (7, 3), (8, 3), (9, 3), (10, 3), (11, 3), (12, 3), (13, 3), (14, 3), (15, 0), (16, 3), (17, 3), (18, 3), (20, 0), (21, 0), (22, 0), (23, 0), (24, 0), (25, 0), (27, 0), (28, 0), (29, 0), (30, 0), (33, 0), (34, 4), (35, 4), (36, 4), (37, 15), (38, 4), (39, 24), (40, 4), (43, 0), (44, 4), (45, 4), (46, 4), (47, 4), (48, 4), (49, 4), (50, 4), (51, 8), (52, 8), (53, 8), (54, 8), (55, 8), (56, 27), (57, 8), (58, 8), (59, 15), (60, 8), (61, 8), (62, 4), (63, 4), (64, 19), (65, 4), (66, 4), (67, 8), (68, 8), (69, 35), (70, 8), (71, 8), (72, 8), (73, 12), (74, 8), (75, 8), (76, 12), (77, 8), (78, 4), (81, 0), (82, 4), (83, 8), (84, 4), (85, 8), (86, 8), (87, 12), (88, 8), (89, 8), (90, 8), (91, 12), (92, 12), (93, 12), (94, 12), (95, 12), (96, 12), (97, 16), (98, 12), (99, 12), (100, 8), (101, 4), (102, 12), (103, 12), (106, 0), (107, 4), (108, 4), (109, 20), (110, 4), (111, 4), (112, 4), (114, 4), (115, 4), (116, 8), (117, 12), (118, 12), (119, 4), (120, 13), (121, 4), (122, 4), (123, 8), (124, 8), (126, 4), (127, 21), (128, 11), (129, 11), (130, 4), (131, 8), (132, 4), (133, 14), (134, 8), (135, 8), (136, 20), (137, 20), (138, 8), (139, 12), (140, 30), (141, 31), (142, 31), (144, 4), (145, 4), (146, 4), (147, 4), (148, 4), (149, 8), (150, 12), (151, 12), (152, 30), (153, 12), (154, 30), (155, 8), (156, 8), (157, 8), (158, 8), (159, 8), (160, 12), (161, 4), (162, 17), (163, 4), (164, 4), (165, 4), (168, 0), (169, 4)]
EXPECTED_DIST={0: 20, 3: 11, 4: 43, 8: 37, 11: 2, 12: 20, 13: 1, 14: 1, 15: 2, 16: 1, 17: 1, 19: 1, 20: 3, 21: 1, 24: 1, 27: 1, 30: 3, 31: 2, 35: 1}
def test_exact_indent_nonblank_count(): assert len(ROWS)==152
def test_exact_indent_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_indent_distribution(): assert dict(sorted(collections.Counter(v for _,v in ROWS).items()))==EXPECTED_DIST
def test_exact_indent_roots():
    assert max(v for _,v in ROWS)==35
    assert next(i for i,v in ROWS if v==35)==69
    assert sum(1 for _,v in ROWS if v%4)==27
    assert SRC.count(chr(9))==0
def test_doc_indent_level_anchors_and_values():
    assert re.findall(r'(?i)indent-level\w*|indent level\w*',DOC)==[]
    assert 'pid-compare indent-level' not in DOC.lower()
    assert re.findall(r'(?i)indent\w*',DOC)==[]
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
