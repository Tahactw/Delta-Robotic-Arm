"""2898 sweep.py docstring count/kind roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Rows are AST
Module/ClassDef/FunctionDef/AsyncFunctionDef docstrings via
ast.get_docstring(clean=False): (kind,line,name,line-count,chars);
documented set is exact sweep docstring anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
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
EXPECTED_ROWS=[('module', 1, '<module>', 40, 2220), ('function', 84, 'preflight_point', 10, 474)]
def test_exact_docstring_count(): assert len(ROWS)==2
def test_exact_docstring_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_kind_roots():
    assert dict(sorted(collections.Counter(r[0] for r in ROWS).items()))=={'function': 1, 'module': 1}
def test_exact_line_count_roots_and_chars():
    assert dict(sorted(collections.Counter(str(r[3]) for r in ROWS).items(),key=lambda kv:int(kv[0])))=={'10': 1, '40': 1}
    assert sum(r[4] for r in ROWS)==2694
def test_doc_docstring_anchors_and_values():
    assert re.findall(r'(?i)docstring\w*',DOC)==['docstring']
    assert 'sweep docstring' not in DOC.lower()
    assert 'see its docstring' in DOC
    assert '12/12' in DOC
    assert 'cycle 10.36 s/cube' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
