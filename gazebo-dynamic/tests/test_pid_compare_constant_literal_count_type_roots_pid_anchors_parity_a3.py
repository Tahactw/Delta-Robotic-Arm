"""2806 pid_compare.py constant-literal count/type roots vs PID.md (static).
AST/text only; target never imported/executed. Count/roots are AST
Constant nodes and their value-type names; documented set is exact
pid-compare constant-literal anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.Constant)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,type(x.value).__name__) for x in NODES]
TYPES=[r[1] for r in ROWS]
EXPECTED_ROWS=[(1, 'str'), (24, 'int'), (27, 'float'), (27, 'float'), (27, 'float'), (28, 'float'), (28, 'float'), (29, 'float'), (29, 'float'), (29, 'float'), (29, 'float'), (30, 'float'), (35, 'int'), (35, 'float'), (36, 'int'), (37, 'int'), (44, 'str'), (46, 'float'), (48, 'float'), (50, 'int'), (58, 'float'), (62, 'float'), (64, 'float'), (65, 'float'), (67, 'str'), (67, 'str'), (68, 'str'), (68, 'float'), (69, 'int'), (70, 'str'), (71, 'str'), (71, 'int'), (72, 'str'), (73, 'int'), (74, 'str'), (75, 'str'), (77, 'str'), (77, 'int'), (87, 'str'), (87, 'int'), (88, 'str'), (89, 'str'), (89, 'int'), (91, 'str'), (92, 'str'), (92, 'int'), (93, 'str'), (93, 'int'), (94, 'str'), (95, 'str'), (96, 'str'), (96, 'int'), (97, 'str'), (98, 'str'), (98, 'str'), (99, 'str'), (99, 'str'), (101, 'str'), (101, 'bool'), (102, 'str'), (102, 'str'), (102, 'int'), (103, 'str'), (103, 'str'), (103, 'int'), (108, 'str'), (108, 'str'), (109, 'str'), (110, 'str'), (110, 'str'), (112, 'bool'), (115, 'str'), (115, 'float'), (115, 'str'), (116, 'float'), (116, 'float'), (117, 'str'), (119, 'float'), (119, 'int'), (120, 'float'), (120, 'float'), (120, 'float'), (120, 'float'), (120, 'float'), (120, 'float'), (123, 'str'), (123, 'int'), (126, 'str'), (126, 'str'), (126, 'str'), (126, 'str'), (126, 'str'), (126, 'float'), (127, 'str'), (128, 'str'), (128, 'str'), (129, 'str'), (130, 'str'), (130, 'str'), (131, 'int'), (132, 'str'), (132, 'str'), (133, 'str'), (135, 'str'), (135, 'str'), (135, 'str'), (135, 'str'), (136, 'str'), (136, 'str'), (136, 'str'), (137, 'str'), (139, 'str'), (140, 'str'), (140, 'str'), (140, 'str'), (141, 'str'), (141, 'str'), (142, 'str'), (142, 'str'), (145, 'str'), (147, 'int'), (147, 'int'), (147, 'int'), (147, 'int'), (147, 'bool'), (148, 'float'), (148, 'float'), (149, 'str'), (149, 'str'), (150, 'str'), (151, 'int'), (151, 'int'), (151, 'int'), (153, 'int'), (153, 'int'), (153, 'int'), (155, 'int'), (155, 'str'), (155, 'str'), (155, 'float'), (156, 'int'), (156, 'str'), (156, 'str'), (157, 'int'), (157, 'str'), (158, 'int'), (158, 'str'), (159, 'int'), (159, 'int'), (160, 'float'), (161, 'str'), (164, 'str'), (164, 'int'), (165, 'int'), (168, 'str')]
def test_exact_constant_literal_count(): assert len(NODES)==155
def test_exact_constant_literal_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_constant_type_counts(): assert dict(sorted(collections.Counter(TYPES).items()))=={'bool': 3, 'float': 33, 'int': 37, 'str': 82}
def test_exact_constant_type_root_set(): assert sorted(set(TYPES))==['bool', 'float', 'int', 'str'] and sum({'bool': 3, 'float': 33, 'int': 37, 'str': 82}.values())==155
def test_doc_constant_literal_anchors_and_values():
    assert re.findall(r'(?i)constant[- ]literal',DOC)==[]
    assert 'pid-compare constant-literal' not in DOC.lower()
    assert re.findall(r'(?i)\bconstant\w*\b',DOC)==[]
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
