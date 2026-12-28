"""2447 seed_gate.py import-statement count/module roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Count/roots are AST Import/
ImportFrom nodes and imported module root names; documented set is exact
import-statement anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,(ast.Import,ast.ImportFrom))],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,type(x).__name__,getattr(x,"module",None),getattr(x,"level",0),tuple((a.name,a.asname) for a in x.names)) for x in NODES]
ROOTS=[]
for x in NODES:
    if isinstance(x,ast.Import): ROOTS += [a.name.split(".")[0] for a in x.names]
    elif x.module: ROOTS.append(x.module.split(".")[0])
def test_exact_import_statement_count(): assert len(NODES)==11
def test_exact_import_statement_rows(): assert ROWS==[(48, 'ImportFrom', '__future__', 0, (('annotations', None),)), (50, 'Import', None, 0, (('argparse', None),)), (51, 'Import', None, 0, (('csv', None),)), (52, 'Import', None, 0, (('json', None),)), (53, 'Import', None, 0, (('math', None),)), (54, 'Import', None, 0, (('re', None),)), (55, 'Import', None, 0, (('sys', None),)), (56, 'Import', None, 0, (('tempfile', None),)), (57, 'ImportFrom', 'dataclasses', 0, (('asdict', None), ('dataclass', None), ('field', None))), (58, 'ImportFrom', 'pathlib', 0, (('Path', None),)), (59, 'ImportFrom', 'typing', 0, (('Iterable', None), ('Optional', None), ('Sequence', None)))]
def test_exact_module_root_list(): assert ROOTS==['__future__', 'argparse', 'csv', 'json', 'math', 're', 'sys', 'tempfile', 'dataclasses', 'pathlib', 'typing']
def test_exact_module_root_set(): assert sorted(set(ROOTS))==['__future__', 'argparse', 'csv', 'dataclasses', 'json', 'math', 'pathlib', 're', 'sys', 'tempfile', 'typing']
def test_doc_import_statement_anchors_and_values():
    assert 'import-statement' not in SRC.lower()
    assert re.findall(r'(?i)import[- ]statement',DOC)==[]
    assert 'seed-gate import-statement' not in DOC.lower()
    assert 'seed_gate' not in DOC
    assert '6/6 verified' in DOC
    assert '1.40' in DOC
