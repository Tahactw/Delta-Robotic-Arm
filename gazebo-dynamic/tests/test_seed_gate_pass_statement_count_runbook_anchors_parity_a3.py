"""2357 seed_gate.py pass-statement count vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Count is AST Pass nodes;
documented set is exact pass-statement anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([(x.lineno,x.col_offset) for x in ast.walk(TREE) if isinstance(x,ast.Pass)])
def test_exact_pass_count(): assert len(NODES)==0
def test_exact_pass_lines(): assert [l for l,_ in NODES]==[]
def test_exact_pass_positions(): assert NODES==[]
def test_no_pass_statement_phrase_in_source_comments(): assert 'pass-statement' not in SRC.lower()
def test_doc_pass_statement_anchors_and_values():
    assert re.findall(r'(?i)pass[- ]statement',DOC)==[]
    assert 'seed-gate pass-statement' not in DOC.lower()
    assert 'seed_gate' not in DOC
    assert re.findall(r'(?i)\bpass\b',DOC)==[]
    assert '1.40' in DOC and '6/6 verified' in DOC and '6/6.' in DOC
