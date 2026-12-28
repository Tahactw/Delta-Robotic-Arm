"""2628 sweep.py attribute-access count/root names vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Count/roots are AST
Attribute nodes and their root names (None when root is not a Name);
documented set is exact sweep attribute-access anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
def _root(node):
    while isinstance(node,ast.Attribute): node=node.value
    return node.id if isinstance(node,ast.Name) else None
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.Attribute)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,_root(x),x.attr,type(x.ctx).__name__) for x in NODES]
ROOTS=[r[1] for r in ROWS]
def test_exact_attribute_access_count(): assert len(NODES)==94
def test_exact_attribute_access_rows(): assert ROWS==[(52, 'sys', 'insert', 'Load'), (52, 'sys', 'path', 'Load'), (52, 'os', 'dirname', 'Load'), (52, 'os', 'path', 'Load'), (52, 'os', 'abspath', 'Load'), (52, 'os', 'path', 'Load'), (56, 'os', 'dirname', 'Load'), (56, 'os', 'path', 'Load'), (56, 'os', 'dirname', 'Load'), (56, 'os', 'path', 'Load'), (56, 'os', 'abspath', 'Load'), (56, 'os', 'path', 'Load'), (63, 'os', 'makedirs', 'Load'), (63, 'os', 'dirname', 'Load'), (63, 'os', 'path', 'Load'), (63, 'os', 'abspath', 'Load'), (63, 'os', 'path', 'Load'), (64, None, 'keys', 'Load'), (66, 'csv', 'DictWriter', 'Load'), (67, 'writer', 'writeheader', 'Load'), (68, 'writer', 'writerows', 'Load'), (73, 'sc_mod', 'analytic_point', 'Load'), (74, 'itertools', 'product', 'Load'), (96, 'sc_mod', 'analytic_point', 'Load'), (98, 'reasons', 'append', 'Load'), (100, 'sc_mod', 'MAX_CLAIMED_PER_COLOR', 'Load'), (101, 'reasons', 'append', 'Load'), (103, 'sc_mod', 'MAX_CLAIMED_PER_COLOR', 'Load'), (105, 'sc_mod', 'Scenario', 'Load'), (110, 'reasons', 'append', 'Load'), (116, 'sc_mod', 'Scenario', 'Load'), (121, 'os', 'environ', 'Load'), (122, 'env', 'update', 'Load'), (122, 'sc', 'env', 'Load'), (131, 'time', 'time', 'Load'), (135, 'row', 'update', 'Load'), (136, None, 'join', 'Load'), (137, 'time', 'time', 'Load'), (141, 'sc', 'manifest', 'Load'), (142, 'os', 'makedirs', 'Load'), (142, 'os', 'join', 'Load'), (142, 'os', 'path', 'Load'), (143, 'os', 'join', 'Load'), (143, 'os', 'path', 'Load'), (145, 'json', 'dump', 'Load'), (146, 'subprocess', 'run', 'Load'), (146, 'sys', 'executable', 'Load'), (150, 'subprocess', 'run', 'Load'), (153, 'subprocess', 'run', 'Load'), (153, 'sys', 'executable', 'Load'), (159, 'os', 'join', 'Load'), (159, 'os', 'path', 'Load'), (161, 'json', 'load', 'Load'), (162, 'score_run', 'score', 'Load'), (164, 'os', 'join', 'Load'), (164, 'os', 'path', 'Load'), (165, 'row', 'update', 'Load'), (167, 'json', 'dumps', 'Load'), (173, None, '__name__', 'Load'), (174, 'time', 'time', 'Load'), (180, 'args', 'quick', 'Load'), (181, 'sc_mod', 'REGATE', 'Load'), (185, 'args', 'gap', 'Load'), (185, 'args', 'colors', 'Load'), (185, 'args', 'cubes', 'Load'), (186, 'itertools', 'product', 'Load'), (189, 'rows', 'append', 'Load'), (189, 'args', 'seed', 'Load'), (190, 'args', 'timeout', 'Load'), (191, 'args', 'force', 'Load'), (192, 'args', 'out', 'Load'), (203, 'argparse', 'ArgumentParser', 'Load'), (204, 'ap', 'add_argument', 'Load'), (205, 'ap', 'add_argument', 'Load'), (206, 'ap', 'add_argument', 'Load'), (211, 'ap', 'add_argument', 'Load'), (214, 'ap', 'add_argument', 'Load'), (215, 'ap', 'add_argument', 'Load'), (216, 'ap', 'add_argument', 'Load'), (217, 'ap', 'add_argument', 'Load'), (218, 'ap', 'add_argument', 'Load'), (219, 'ap', 'add_argument', 'Load'), (220, 'ap', 'parse_args', 'Load'), (221, 'args', 'analytic', 'Load'), (221, 'args', 'gazebo', 'Load'), (222, 'ap', 'error', 'Load'), (223, 'args', 'out', 'Load'), (224, 'args', 'out', 'Store'), (224, 'os', 'join', 'Load'), (224, 'os', 'path', 'Load'), (226, 'args', 'analytic', 'Load'), (227, 'args', 'out', 'Load'), (227, 'args', 'analytic', 'Load'), (231, 'sys', 'exit', 'Load')]
def test_exact_attribute_root_list(): assert ROOTS==['sys', 'sys', 'os', 'os', 'os', 'os', 'os', 'os', 'os', 'os', 'os', 'os', 'os', 'os', 'os', 'os', 'os', None, 'csv', 'writer', 'writer', 'sc_mod', 'itertools', 'sc_mod', 'reasons', 'sc_mod', 'reasons', 'sc_mod', 'sc_mod', 'reasons', 'sc_mod', 'os', 'env', 'sc', 'time', 'row', None, 'time', 'sc', 'os', 'os', 'os', 'os', 'os', 'json', 'subprocess', 'sys', 'subprocess', 'subprocess', 'sys', 'os', 'os', 'json', 'score_run', 'os', 'os', 'row', 'json', None, 'time', 'args', 'sc_mod', 'args', 'args', 'args', 'itertools', 'rows', 'args', 'args', 'args', 'args', 'argparse', 'ap', 'ap', 'ap', 'ap', 'ap', 'ap', 'ap', 'ap', 'ap', 'ap', 'ap', 'args', 'args', 'ap', 'args', 'args', 'os', 'os', 'args', 'args', 'args', 'sys']
def test_exact_attribute_root_set_and_counts():
    assert sorted({r for r in ROOTS if r is not None})==['ap', 'argparse', 'args', 'csv', 'env', 'itertools', 'json', 'os', 'reasons', 'row', 'rows', 'sc', 'sc_mod', 'score_run', 'subprocess', 'sys', 'time', 'writer']
    assert ROOTS.count(None)==3
    assert {r:ROOTS.count(r) for r in set(ROOTS)}=={None: 3, 'ap': 12, 'argparse': 1, 'args': 15, 'csv': 1, 'env': 1, 'itertools': 2, 'json': 3, 'os': 27, 'reasons': 3, 'row': 2, 'rows': 1, 'sc': 2, 'sc_mod': 7, 'score_run': 1, 'subprocess': 3, 'sys': 5, 'time': 3, 'writer': 2}
    assert {c:sum(1 for r in ROWS if r[3]==c) for c in {r[3] for r in ROWS}}=={'Load': 93, 'Store': 1}
def test_doc_attribute_access_anchors_and_values():
    assert re.findall(r'(?i)attribute[- ]access',DOC)==[]
    assert re.findall(r'(?i)attribute',DOC)==[]
    assert 'sweep attribute-access' not in DOC.lower()
    assert '12/12 verified' in DOC
    assert 'cycle 10.36 s/cube' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
