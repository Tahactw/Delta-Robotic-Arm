"""2626 pid_compare.py attribute-access count/root names vs PID.md (static).
AST/text only; target never imported/executed. Count/roots are AST
Attribute nodes and their root names (None when root is not a Name);
documented set is exact pid-compare attribute-access anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
def _root(node):
    while isinstance(node,ast.Attribute): node=node.value
    return node.id if isinstance(node,ast.Name) else None
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.Attribute)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,_root(x),x.attr,type(x.ctx).__name__) for x in NODES]
ROOTS=[r[1] for r in ROWS]
def test_exact_attribute_access_count(): assert len(NODES)==63
def test_exact_attribute_access_rows(): assert ROWS==[(24, 'sys', 'insert', 'Load'), (24, 'sys', 'path', 'Load'), (24, 'os', 'dirname', 'Load'), (24, 'os', 'path', 'Load'), (35, 'p', 'rod_mass', 'Load'), (35, 'p', 'effector_mass', 'Load'), (35, 'p', 'payload_mass', 'Load'), (36, 'p', 'upper_arm_inertia', 'Load'), (36, 'p', 'upper_arm_mass', 'Load'), (36, 'p', 'upper_arm_com', 'Load'), (37, 'p', 'l_upper', 'Load'), (38, 'p', 'gravity', 'Load'), (38, 'p', 'upper_arm_mass', 'Load'), (38, 'p', 'upper_arm_com', 'Load'), (39, 'p', 'l_upper', 'Load'), (53, 'math', 'cos', 'Load'), (54, 'ctl', 'step', 'Load'), (55, 'ctl', 'integral', 'Store'), (56, 'ctl', 'integral', 'Load'), (57, 'rows', 'append', 'Load'), (58, 'math', 'tanh', 'Load'), (59, 'math', 'cos', 'Load'), (72, 'math', 'sqrt', 'Load'), (75, 'math', 'sqrt', 'Load'), (77, 'ctl', 'saturation_fraction', 'Load'), (83, 'csv', 'DictReader', 'Load'), (95, 'math', 'sqrt', 'Load'), (107, 'argparse', 'ArgumentParser', 'Load'), (108, 'ap', 'add_argument', 'Load'), (110, 'ap', 'add_argument', 'Load'), (111, 'ap', 'parse_args', 'Load'), (112, 'os', 'makedirs', 'Load'), (112, 'args', 'out_dir', 'Load'), (122, 'args', 'log', 'Load'), (123, 'item', 'split', 'Load'), (130, 'os', 'join', 'Load'), (130, 'os', 'path', 'Load'), (130, 'args', 'out_dir', 'Load'), (131, 'json', 'dump', 'Load'), (132, 'os', 'join', 'Load'), (132, 'os', 'path', 'Load'), (132, 'args', 'out_dir', 'Load'), (134, 'csv', 'writer', 'Load'), (135, 'w', 'writerow', 'Load'), (138, 'bench', 'items', 'Load'), (139, 'w', 'writerow', 'Load'), (145, 'matplotlib', 'use', 'Load'), (147, 'plt', 'subplots', 'Load'), (151, None, 'plot', 'Load'), (153, None, 'plot', 'Load'), (155, None, 'axhline', 'Load'), (156, None, 'set_title', 'Load'), (157, None, 'set_title', 'Load'), (158, None, 'set_xlabel', 'Load'), (160, 'ax', 'legend', 'Load'), (160, 'ax', 'grid', 'Load'), (161, 'fig', 'suptitle', 'Load'), (163, 'fig', 'tight_layout', 'Load'), (164, 'fig', 'savefig', 'Load'), (164, 'os', 'join', 'Load'), (164, 'os', 'path', 'Load'), (164, 'args', 'out_dir', 'Load'), (165, 'json', 'dumps', 'Load')]
def test_exact_attribute_root_list(): assert ROOTS==['sys', 'sys', 'os', 'os', 'p', 'p', 'p', 'p', 'p', 'p', 'p', 'p', 'p', 'p', 'p', 'math', 'ctl', 'ctl', 'ctl', 'rows', 'math', 'math', 'math', 'math', 'ctl', 'csv', 'math', 'argparse', 'ap', 'ap', 'ap', 'os', 'args', 'args', 'item', 'os', 'os', 'args', 'json', 'os', 'os', 'args', 'csv', 'w', 'bench', 'w', 'matplotlib', 'plt', None, None, None, None, None, None, 'ax', 'ax', 'fig', 'fig', 'fig', 'os', 'os', 'args', 'json']
def test_exact_attribute_root_set_and_counts():
    assert sorted({r for r in ROOTS if r is not None})==['ap', 'argparse', 'args', 'ax', 'bench', 'csv', 'ctl', 'fig', 'item', 'json', 'math', 'matplotlib', 'os', 'p', 'plt', 'rows', 'sys', 'w']
    assert ROOTS.count(None)==6
    assert {r:ROOTS.count(r) for r in set(ROOTS)}=={None: 6, 'ap': 3, 'argparse': 1, 'args': 5, 'ax': 2, 'bench': 1, 'csv': 2, 'ctl': 4, 'fig': 3, 'item': 1, 'json': 2, 'math': 6, 'matplotlib': 1, 'os': 9, 'p': 11, 'plt': 1, 'rows': 1, 'sys': 2, 'w': 2}
    assert {c:sum(1 for r in ROWS if r[3]==c) for c in {r[3] for r in ROWS}}=={'Load': 62, 'Store': 1}
def test_doc_attribute_access_anchors_and_values():
    assert re.findall(r'(?i)attribute[- ]access',DOC)==[]
    assert re.findall(r'(?i)attribute',DOC)==[]
    assert 'pid-compare attribute-access' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
