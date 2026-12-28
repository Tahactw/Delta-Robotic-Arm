"""2926 pid_compare.py generator-expression count/element roots vs PID.md (static).
AST/text only; target never imported/executed. Rows are AST GeneratorExp:
(line,element-type,comprehension-count,if-count,async-count,iter-types);
documented set is exact pid-compare generator-expression anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.GeneratorExp):
            rows.append((x.lineno,type(x.elt).__name__,len(x.generators),sum(len(g.ifs) for g in x.generators),sum(g.is_async for g in x.generators),tuple(type(g.iter).__name__ for g in x.generators)))
    return sorted(rows)
ROWS=_rows()
EXPECTED_ROWS=[(63, 'Name', 1, 1, 0, ('Name',)), (68, 'Name', 1, 0, 0, ('Name',)), (73, 'BinOp', 1, 0, 0, ('Name',)), (74, 'Call', 1, 0, 0, ('Name',)), (76, 'BinOp', 1, 0, 0, ('Name',)), (95, 'BinOp', 1, 0, 0, ('Name',)), (96, 'Call', 1, 0, 0, ('Name',)), (98, 'Call', 1, 0, 0, ('Name',)), (99, 'Call', 1, 0, 0, ('Name',))]
def test_exact_generator_expression_count(): assert len(ROWS)==9
def test_exact_generator_expression_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_element_roots():
    assert dict(sorted(collections.Counter(r[1] for r in ROWS).items()))=={'BinOp': 3, 'Call': 4, 'Name': 2}
def test_exact_comprehension_if_async_roots():
    assert dict(sorted(collections.Counter(str(r[2]) for r in ROWS).items(),key=lambda kv:int(kv[0])))=={'1': 9}
    assert dict(sorted(collections.Counter(str(r[3]) for r in ROWS).items(),key=lambda kv:int(kv[0])))=={'0': 8, '1': 1}
    assert dict(sorted(collections.Counter(str(r[4]) for r in ROWS).items(),key=lambda kv:int(kv[0])))=={'0': 9}
def test_doc_generator_expression_anchors_and_values():
    assert re.findall(r'(?i)generator-expression\w*|generatorexp\w*',DOC)==[]
    assert re.findall(r'(?i)generator\w*',DOC)==[]
    assert 'pid-compare generator-expression' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
