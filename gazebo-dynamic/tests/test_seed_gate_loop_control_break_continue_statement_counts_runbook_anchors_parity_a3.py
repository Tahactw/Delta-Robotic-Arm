"""2326 seed_gate.py loop-control break/continue statement counts vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Counts are AST Break/Continue
node counts in source order; documented set is exact phrase/token anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([(x.lineno,x.col_offset,type(x).__name__) for x in ast.walk(TREE) if isinstance(x,(ast.Break,ast.Continue))])
def test_exact_break_count(): assert sum(k=="Break" for _,_,k in NODES)==0
def test_exact_continue_count(): assert sum(k=="Continue" for _,_,k in NODES)==1
def test_exact_total_and_order(): assert [(l,k) for l,_,k in NODES]==[(338, 'Continue')]
def test_exact_statement_lines(): assert [l for l,_,_ in NODES]==[338]
def test_doc_loop_control_anchors_and_values():
    assert re.findall(r'(?i)loop[- ]control',DOC)==[]
    assert re.findall(r'(?i)\bbreak\b',DOC)==[]
    assert re.findall(r'(?i)\bcontinue\b',DOC)==[]
    assert 'seed-gate loop-control' not in DOC.lower()
    assert 'seed_gate' not in DOC
    assert '1.40' in DOC and '6/6' in DOC
