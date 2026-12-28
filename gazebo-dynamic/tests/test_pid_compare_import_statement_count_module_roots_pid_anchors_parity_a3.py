"""2446 pid_compare.py import-statement count/module roots vs PID.md (static).
AST/text only; target never imported/executed. Count/roots are AST Import/
ImportFrom nodes and imported module root names; documented set is exact
import-statement anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,(ast.Import,ast.ImportFrom))],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,type(x).__name__,getattr(x,"module",None),getattr(x,"level",0),tuple((a.name,a.asname) for a in x.names)) for x in NODES]
ROOTS=[]
for x in NODES:
    if isinstance(x,ast.Import): ROOTS += [a.name.split(".")[0] for a in x.names]
    elif x.module: ROOTS.append(x.module.split(".")[0])
def test_exact_import_statement_count(): assert len(NODES)==4
def test_exact_import_statement_rows(): assert ROWS==[(23, 'Import', None, 0, (('argparse', None), ('csv', None), ('json', None), ('math', None), ('os', None), ('sys', None))), (25, 'ImportFrom', 'control', 0, (('TorqueController', None), ('FeedforwardParams', None), ('TORQUE_CAP_NM', None))), (144, 'Import', None, 0, (('matplotlib', None),)), (146, 'Import', None, 0, (('matplotlib.pyplot', 'plt'),))]
def test_exact_module_root_list(): assert ROOTS==['argparse', 'csv', 'json', 'math', 'os', 'sys', 'control', 'matplotlib', 'matplotlib']
def test_exact_module_root_set(): assert sorted(set(ROOTS))==['argparse', 'control', 'csv', 'json', 'math', 'matplotlib', 'os', 'sys']
def test_doc_import_statement_anchors_and_values():
    assert 'import-statement' not in SRC.lower()
    assert re.findall(r'(?i)import[- ]statement',DOC)==[]
    assert 'pid-compare import-statement' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
