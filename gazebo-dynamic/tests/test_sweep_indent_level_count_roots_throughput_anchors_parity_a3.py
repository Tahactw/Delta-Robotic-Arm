"""3198 sweep.py indent-level count/roots vs THROUGHPUT.md (static).
Text only; target never imported/executed. Indent level is leading
spaces on non-blank lines; documented set is exact sweep indent-level anchors.
"""
import collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text()
ROWS=[(i+1,len(line)-len(line.lstrip(" "))) for i,line in enumerate(SRC.splitlines()) if line.strip()]
EXPECTED_ROWS=[(1, 0), (2, 0), (4, 0), (5, 0), (7, 2), (8, 6), (9, 6), (10, 6), (12, 2), (13, 6), (14, 6), (15, 6), (16, 6), (17, 6), (18, 6), (19, 6), (20, 6), (21, 6), (22, 6), (23, 6), (24, 6), (25, 6), (26, 6), (27, 6), (28, 6), (29, 6), (30, 6), (31, 6), (32, 6), (33, 6), (34, 6), (35, 6), (36, 6), (37, 6), (38, 6), (39, 6), (40, 6), (41, 6), (42, 0), (43, 0), (44, 0), (45, 0), (46, 0), (47, 0), (48, 0), (49, 0), (50, 0), (52, 0), (53, 0), (54, 0), (56, 0), (57, 0), (58, 0), (59, 0), (62, 0), (63, 4), (64, 4), (65, 4), (66, 8), (67, 8), (68, 8), (69, 4), (72, 0), (73, 4), (74, 12), (75, 4), (76, 4), (77, 4), (78, 10), (79, 10), (80, 10), (81, 4), (84, 0), (85, 4), (87, 4), (88, 4), (89, 4), (90, 4), (91, 4), (92, 4), (93, 4), (94, 4), (95, 4), (96, 4), (97, 4), (98, 8), (99, 4), (100, 4), (101, 8), (102, 12), (103, 12), (104, 4), (105, 8), (106, 25), (107, 25), (108, 25), (109, 4), (110, 8), (111, 4), (114, 0), (115, 14), (116, 4), (117, 26), (118, 24), (119, 26), (120, 26), (121, 4), (122, 4), (123, 4), (124, 11), (125, 11), (126, 11), (127, 11), (128, 11), (129, 11), (130, 11), (131, 4), (132, 4), (133, 8), (134, 8), (135, 12), (136, 23), (137, 23), (138, 12), (139, 12), (140, 4), (141, 8), (142, 8), (143, 8), (144, 31), (145, 12), (146, 8), (147, 24), (148, 23), (149, 23), (150, 8), (151, 23), (152, 23), (153, 8), (154, 24), (155, 24), (156, 23), (157, 23), (158, 23), (159, 8), (160, 31), (161, 12), (162, 8), (163, 12), (164, 12), (165, 8), (166, 19), (167, 19), (168, 19), (169, 19), (170, 19), (171, 19), (172, 4), (173, 8), (174, 4), (175, 4), (176, 4), (179, 0), (180, 4), (181, 8), (182, 8), (183, 19), (184, 4), (185, 8), (186, 18), (187, 4), (188, 4), (189, 8), (190, 30), (191, 30), (192, 8), (193, 4), (194, 4), (195, 8), (196, 38), (197, 38), (198, 8), (199, 4), (202, 0), (203, 4), (204, 4), (205, 4), (206, 4), (207, 20), (208, 25), (209, 25), (210, 25), (211, 4), (212, 20), (213, 25), (214, 4), (215, 4), (216, 4), (217, 4), (218, 4), (219, 4), (220, 4), (221, 4), (222, 8), (223, 4), (224, 8), (225, 12), (226, 12), (227, 4), (230, 0), (231, 4)]
EXPECTED_DIST={0: 27, 2: 2, 4: 60, 6: 32, 8: 28, 10: 3, 11: 7, 12: 12, 14: 1, 18: 1, 19: 7, 20: 2, 23: 9, 24: 4, 25: 7, 26: 3, 30: 2, 31: 2, 38: 2}
def test_exact_indent_nonblank_count(): assert len(ROWS)==211
def test_exact_indent_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_indent_distribution(): assert dict(sorted(collections.Counter(v for _,v in ROWS).items()))==EXPECTED_DIST
def test_exact_indent_roots():
    assert max(v for _,v in ROWS)==38
    assert next(i for i,v in ROWS if v==38)==196
    assert sum(1 for _,v in ROWS if v%4)==78
    assert SRC.count(chr(9))==0
def test_doc_indent_level_anchors_and_values():
    assert re.findall(r'(?i)indent-level\w*|indent level\w*',DOC)==[]
    assert 'sweep indent-level' not in DOC.lower()
    assert re.findall(r'(?i)indent\w*',DOC)==[]
    assert '12/12' in DOC
    assert '10.36' in DOC
    assert '0.79%' in DOC
    assert '13.0' in DOC
