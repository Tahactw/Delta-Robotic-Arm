"""2808 sweep.py constant-literal count/type roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Count/roots are AST
Constant nodes and their value-type names; documented set is exact
sweep constant-literal anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.Constant)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,type(x.value).__name__) for x in NODES]
TYPES=[r[1] for r in ROWS]
EXPECTED_ROWS=[(2, 'str'), (52, 'int'), (57, 'float'), (57, 'float'), (57, 'float'), (58, 'int'), (58, 'int'), (58, 'int'), (58, 'int'), (59, 'float'), (59, 'float'), (59, 'float'), (59, 'float'), (63, 'bool'), (64, 'int'), (65, 'str'), (65, 'str'), (69, 'str'), (69, 'str'), (69, 'str'), (76, 'str'), (77, 'str'), (77, 'str'), (77, 'str'), (81, 'int'), (85, 'str'), (97, 'str'), (98, 'str'), (102, 'str'), (102, 'str'), (103, 'str'), (105, 'str'), (105, 'str'), (106, 'str'), (107, 'str'), (108, 'str'), (110, 'str'), (114, 'int'), (115, 'bool'), (116, 'str'), (116, 'str'), (117, 'str'), (118, 'str'), (119, 'str'), (120, 'str'), (123, 'str'), (123, 'str'), (123, 'str'), (124, 'str'), (124, 'int'), (124, 'str'), (125, 'str'), (125, 'str'), (126, 'str'), (126, 'str'), (126, 'str'), (127, 'str'), (127, 'str'), (127, 'str'), (127, 'str'), (127, 'str'), (127, 'str'), (128, 'str'), (128, 'str'), (128, 'str'), (128, 'str'), (129, 'str'), (129, 'str'), (129, 'str'), (129, 'str'), (130, 'str'), (130, 'str'), (135, 'str'), (136, 'str'), (136, 'int'), (137, 'int'), (138, 'bool'), (142, 'str'), (142, 'bool'), (143, 'str'), (144, 'str'), (144, 'str'), (145, 'int'), (146, 'str'), (147, 'str'), (147, 'str'), (148, 'bool'), (149, 'bool'), (149, 'bool'), (150, 'str'), (150, 'str'), (150, 'str'), (150, 'str'), (151, 'bool'), (152, 'bool'), (152, 'bool'), (153, 'str'), (154, 'str'), (154, 'str'), (155, 'str'), (155, 'str'), (156, 'bool'), (157, 'bool'), (157, 'bool'), (159, 'str'), (160, 'str'), (164, 'str'), (164, 'str'), (165, 'str'), (165, 'str'), (166, 'str'), (167, 'str'), (168, 'str'), (169, 'str'), (170, 'str'), (171, 'str'), (173, 'str'), (173, 'str'), (173, 'int'), (174, 'str'), (174, 'int'), (175, 'bool'), (182, 'str'), (182, 'str'), (182, 'str'), (183, 'str'), (183, 'str'), (193, 'str'), (193, 'str'), (195, 'str'), (196, 'str'), (197, 'str'), (198, 'str'), (199, 'int'), (202, 'NoneType'), (204, 'str'), (204, 'str'), (205, 'str'), (205, 'str'), (206, 'str'), (206, 'str'), (207, 'str'), (211, 'str'), (211, 'str'), (212, 'str'), (214, 'str'), (214, 'float'), (215, 'str'), (215, 'int'), (215, 'int'), (215, 'int'), (216, 'str'), (216, 'int'), (217, 'str'), (217, 'int'), (218, 'str'), (218, 'int'), (219, 'str'), (219, 'NoneType'), (222, 'str'), (223, 'NoneType'), (225, 'str'), (226, 'str'), (226, 'str'), (230, 'str')]
def test_exact_constant_literal_count(): assert len(NODES)==165
def test_exact_constant_literal_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_constant_type_counts(): assert dict(sorted(collections.Counter(TYPES).items()))=={'NoneType': 3, 'bool': 14, 'float': 8, 'int': 21, 'str': 119}
def test_exact_constant_type_root_set(): assert sorted(set(TYPES))==['NoneType', 'bool', 'float', 'int', 'str'] and sum({'NoneType': 3, 'bool': 14, 'float': 8, 'int': 21, 'str': 119}.values())==165
def test_doc_constant_literal_anchors_and_values():
    assert re.findall(r'(?i)constant[- ]literal',DOC)==[]
    assert 'sweep constant-literal' not in DOC.lower()
    assert re.findall(r'(?i)\bconstant\w*\b',DOC)==[]
    assert '12/12' in DOC
    assert '10.36' in DOC
    assert '0.79%' in DOC
    assert '13.0' in DOC
