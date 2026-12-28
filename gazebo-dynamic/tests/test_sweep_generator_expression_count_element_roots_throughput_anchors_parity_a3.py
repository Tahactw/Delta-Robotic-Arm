"""2928 sweep.py generator-expression count/element roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Rows are AST GeneratorExp:
(line,element-type,comprehension-count,if-count,async-count,iter-types);
documented set is exact sweep generator-expression anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.GeneratorExp):
            rows.append((x.lineno,type(x.elt).__name__,len(x.generators),sum(len(g.ifs) for g in x.generators),sum(g.is_async for g in x.generators),tuple(type(g.iter).__name__ for g in x.generators)))
    return sorted(rows)
ROWS=_rows()
EXPECTED_ROWS=[]
def test_exact_generator_expression_count(): assert len(ROWS)==0
def test_exact_generator_expression_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_element_roots():
    assert dict(sorted(collections.Counter(r[1] for r in ROWS).items()))=={}
def test_exact_comprehension_if_async_roots():
    assert dict(sorted(collections.Counter(str(r[2]) for r in ROWS).items(),key=lambda kv:int(kv[0])))=={}
    assert dict(sorted(collections.Counter(str(r[3]) for r in ROWS).items(),key=lambda kv:int(kv[0])))=={}
    assert dict(sorted(collections.Counter(str(r[4]) for r in ROWS).items(),key=lambda kv:int(kv[0])))=={}
def test_doc_generator_expression_anchors_and_values():
    assert re.findall(r'(?i)generator-expression\w*|generatorexp\w*',DOC)==[]
    assert re.findall(r'(?i)generator\w*',DOC)==['generator','generator']
    assert 'sweep generator-expression' not in DOC.lower()
    assert '12/12' in DOC
    assert 'cycle 10.36 s/cube' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
