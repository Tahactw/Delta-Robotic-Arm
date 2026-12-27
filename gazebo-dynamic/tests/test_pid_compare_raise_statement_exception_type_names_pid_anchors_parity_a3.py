"""1812 pid_compare.py raise-statement exception type names vs PID.md (static).
AST/text only; target never imported/executed. Bench analytic; PD seed 42 not claimed.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)

def _raises():
    rows=[]
    for n in ast.walk(TREE):
        if isinstance(n,ast.Raise):
            e=n.exc
            if isinstance(e,ast.Call): e=e.func
            parts=[]
            while isinstance(e,ast.Attribute): parts.append(e.attr); e=e.value
            if isinstance(e,ast.Name): parts.append(e.id)
            full=".".join(reversed(parts)); root=parts[-1] if parts else None
            rows.append((n.lineno,n.col_offset,full,root,n.cause is not None))
    return [(f,r,c) for _,_,f,r,c in sorted(rows)]
RAISES=_raises()

def test_exact_raise_statements(): assert RAISES==[]
def test_exact_raise_root_names(): assert [r for _,r,_ in RAISES]==[]
def test_no_raise_cause_or_bare_reraise():
    assert [n for n in ast.walk(TREE) if isinstance(n,ast.Raise)]==[]
def test_doc_raise_anchors_empty_parity():
    assert re.findall(r"(?i)\braise[sd]?\b",DOC)==[]
    assert re.findall(r"\b\w*(?:Error|Exception)\b",DOC)==[]
def test_value_anchors_kept():
    assert "kp=8, kd=0.55, ki=1.2" in DOC and "hard cap 1.40" in DOC and "±0.03" in DOC
    assert "PD seed 42 | interrupted by VM restart, not claimed" in DOC
