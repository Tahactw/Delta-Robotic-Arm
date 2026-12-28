"""2325 pid_compare.py loop-control break/continue statement counts vs PID.md (static).
AST/text only; target never imported/executed. Counts are AST Break/Continue
node counts in source order; documented set is exact phrase/token anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([(x.lineno,x.col_offset,type(x).__name__) for x in ast.walk(TREE) if isinstance(x,(ast.Break,ast.Continue))])
def test_exact_break_count(): assert sum(k=="Break" for _,_,k in NODES)==0
def test_exact_continue_count(): assert sum(k=="Continue" for _,_,k in NODES)==0
def test_exact_total_and_order(): assert [(l,k) for l,_,k in NODES]==[]
def test_exact_statement_lines(): assert [l for l,_,_ in NODES]==[]
def test_doc_loop_control_anchors_and_values():
    assert re.findall(r'(?i)loop[- ]control',DOC)==[]
    assert re.findall(r'(?i)\bbreak\b',DOC)==[]
    assert re.findall(r'(?i)\bcontinue\b',DOC)==[]
    assert 'pid-compare loop-control' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC and 'clamp ±0.03' in DOC and '1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
