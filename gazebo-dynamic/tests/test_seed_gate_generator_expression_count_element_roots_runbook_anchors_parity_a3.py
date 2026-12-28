"""2927 seed_gate.py generator-expression count/element roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Rows are AST GeneratorExp:
(line,element-type,comprehension-count,if-count,async-count,iter-types);
documented set is exact seed-gate generator-expression anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.GeneratorExp):
            rows.append((x.lineno,type(x.elt).__name__,len(x.generators),sum(len(g.ifs) for g in x.generators),sum(g.is_async for g in x.generators),tuple(type(g.iter).__name__ for g in x.generators)))
    return sorted(rows)
ROWS=_rows()
EXPECTED_ROWS=[(166, 'Compare', 1, 0, 0, ('Name',)), (240, 'Attribute', 1, 0, 0, ('Name',)), (296, 'Compare', 1, 0, 0, ('Name',)), (298, 'Compare', 1, 0, 0, ('Name',)), (300, 'Compare', 1, 0, 0, ('Name',)), (303, 'Compare', 1, 0, 0, ('Name',)), (358, 'Call', 1, 0, 0, ('Name',)), (414, 'Attribute', 1, 0, 0, ('Name',)), (418, 'Attribute', 1, 0, 0, ('Name',))]
def test_exact_generator_expression_count(): assert len(ROWS)==9
def test_exact_generator_expression_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_element_roots():
    assert dict(sorted(collections.Counter(r[1] for r in ROWS).items()))=={'Attribute': 3, 'Call': 1, 'Compare': 5}
def test_exact_comprehension_if_async_roots():
    assert dict(sorted(collections.Counter(str(r[2]) for r in ROWS).items(),key=lambda kv:int(kv[0])))=={'1': 9}
    assert dict(sorted(collections.Counter(str(r[3]) for r in ROWS).items(),key=lambda kv:int(kv[0])))=={'0': 9}
    assert dict(sorted(collections.Counter(str(r[4]) for r in ROWS).items(),key=lambda kv:int(kv[0])))=={'0': 9}
def test_doc_generator_expression_anchors_and_values():
    assert re.findall(r'(?i)generator-expression\w*|generatorexp\w*',DOC)==[]
    assert re.findall(r'(?i)generator\w*',DOC)==[]
    assert 'seed-gate generator-expression' not in DOC.lower()
    assert 'seed_gate' not in DOC
    assert '6/6 verified' in DOC
    assert '1.40' in DOC
