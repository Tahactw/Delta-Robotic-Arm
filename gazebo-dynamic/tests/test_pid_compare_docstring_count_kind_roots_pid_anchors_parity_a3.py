"""2896 pid_compare.py docstring count/kind roots vs PID.md (static).
AST/text only; target never imported/executed. Rows are AST
Module/ClassDef/FunctionDef/AsyncFunctionDef docstrings via
ast.get_docstring(clean=False): (kind,line,name,line-count,chars);
documented set is exact pid-compare docstring anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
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
EXPECTED_ROWS=[('module', 1, '<module>', 21, 1128), ('function', 43, 'run_step', 1, 59)]
def test_exact_docstring_count(): assert len(ROWS)==2
def test_exact_docstring_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_kind_roots():
    assert dict(sorted(collections.Counter(r[0] for r in ROWS).items()))=={'function': 1, 'module': 1}
def test_exact_line_count_roots_and_chars():
    assert dict(sorted(collections.Counter(str(r[3]) for r in ROWS).items(),key=lambda kv:int(kv[0])))=={'1': 1, '21': 1}
    assert sum(r[4] for r in ROWS)==1187
def test_doc_docstring_anchors_and_values():
    assert re.findall(r'(?i)docstring\w*',DOC)==[]
    assert 'pid-compare docstring' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
