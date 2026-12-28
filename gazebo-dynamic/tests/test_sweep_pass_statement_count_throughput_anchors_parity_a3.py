"""2358 sweep.py pass-statement count vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Count is AST Pass nodes;
documented set is exact pass-statement anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([(x.lineno,x.col_offset) for x in ast.walk(TREE) if isinstance(x,ast.Pass)])
def test_exact_pass_count(): assert len(NODES)==0
def test_exact_pass_lines(): assert [l for l,_ in NODES]==[]
def test_exact_pass_positions(): assert NODES==[]
def test_no_pass_statement_phrase_in_source_comments(): assert 'pass-statement' not in SRC.lower()
def test_doc_pass_statement_anchors_and_values():
    assert re.findall(r'(?i)pass[- ]statement',DOC)==[]
    assert 'sweep pass-statement' not in DOC.lower()
    assert re.findall(r'(?i)\bpass\b',DOC)==['PASS','pass','pass','PASS','PASS']
    assert '12/12 verified' in DOC and '10.36 s/cube, saturation 0.79%' in DOC and '13.0 cubes/min claim are withdrawn' in DOC
