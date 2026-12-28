"""2897 seed_gate.py docstring count/kind roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Rows are AST
Module/ClassDef/FunctionDef/AsyncFunctionDef docstrings via
ast.get_docstring(clean=False): (kind,line,name,line-count,chars);
documented set is exact seed-gate docstring anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
def _rows():
    rows=[]
    def add(kind,node,name):
        ds=ast.get_docstring(node,clean=False)
        if ds is not None: rows.append((kind,getattr(node,"lineno",1),name,len(ds.splitlines()),len(ds)))
    add("module",TREE,"<module>")
    for x in ast.walk(TREE):
        if isinstance(x,ast.ClassDef): add("class",x,x.name)
        elif isinstance(x,(ast.FunctionDef,ast.AsyncFunctionDef)): add("function",x,x.name)
    return sorted(rows,key=lambda r:r[1])
ROWS=_rows()
EXPECTED_ROWS=[('module', 1, '<module>', 44, 2378), ('class', 70, 'DataError', 1, 60), ('function', 109, 'load_run_result', 1, 64), ('function', 144, 'load_control_log', 1, 73), ('function', 272, 'run_self_test', 1, 65)]
def test_exact_docstring_count(): assert len(ROWS)==5
def test_exact_docstring_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_kind_roots():
    assert dict(sorted(collections.Counter(r[0] for r in ROWS).items()))=={'class': 1, 'function': 3, 'module': 1}
def test_exact_line_count_roots_and_chars():
    assert dict(sorted(collections.Counter(str(r[3]) for r in ROWS).items(),key=lambda kv:int(kv[0])))=={'1': 4, '44': 1}
    assert sum(r[4] for r in ROWS)==2640
def test_doc_docstring_anchors_and_values():
    assert re.findall(r'(?i)docstring\w*',DOC)==[]
    assert 'seed-gate docstring' not in DOC.lower()
    assert 'seed_gate' not in DOC
    assert '6/6 verified' in DOC
    assert '1.40' in DOC
