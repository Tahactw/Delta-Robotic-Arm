"""2448 sweep.py import-statement count/module roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Count/roots are AST Import/
ImportFrom nodes and imported module root names; documented set is exact
import-statement anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,(ast.Import,ast.ImportFrom))],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,type(x).__name__,getattr(x,"module",None),getattr(x,"level",0),tuple((a.name,a.asname) for a in x.names)) for x in NODES]
ROOTS=[]
for x in NODES:
    if isinstance(x,ast.Import): ROOTS += [a.name.split(".")[0] for a in x.names]
    elif x.module: ROOTS.append(x.module.split(".")[0])
def test_exact_import_statement_count(): assert len(NODES)==10
def test_exact_import_statement_rows(): assert ROWS==[(43, 'Import', None, 0, (('argparse', None),)), (44, 'Import', None, 0, (('csv', None),)), (45, 'Import', None, 0, (('itertools', None),)), (46, 'Import', None, 0, (('json', None),)), (47, 'Import', None, 0, (('os', None),)), (48, 'Import', None, 0, (('subprocess', None),)), (49, 'Import', None, 0, (('sys', None),)), (50, 'Import', None, 0, (('time', None),)), (53, 'Import', None, 0, (('scenario', 'sc_mod'),)), (54, 'Import', None, 0, (('score_run', None),))]
def test_exact_module_root_list(): assert ROOTS==['argparse', 'csv', 'itertools', 'json', 'os', 'subprocess', 'sys', 'time', 'scenario', 'score_run']
def test_exact_module_root_set(): assert sorted(set(ROOTS))==['argparse', 'csv', 'itertools', 'json', 'os', 'scenario', 'score_run', 'subprocess', 'sys', 'time']
def test_doc_import_statement_anchors_and_values():
    assert 'import-statement' not in SRC.lower()
    assert re.findall(r'(?i)import[- ]statement',DOC)==[]
    assert 'sweep import-statement' not in DOC.lower()
    assert '12/12 verified' in DOC
    assert 'cycle 10.36' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
