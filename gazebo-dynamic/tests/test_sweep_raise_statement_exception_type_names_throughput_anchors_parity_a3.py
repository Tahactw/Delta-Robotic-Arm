"""1814 sweep.py raise-statement exception type names vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Measured anchors are Dash gate record, not re-measured.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)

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
def test_handlers_record_instead_of_raising():
    handlers=[ast.unparse(h.type) for n in ast.walk(TREE) if isinstance(n,ast.Try) for h in n.handlers]
    assert handlers==["ValueError","Exception"]
    assert "scenario_invalid:" in SRC and '"failures"' in SRC
def test_doc_raise_anchors_divergence():
    # Doc-only: THROUGHPUT says kinematics.ik raises ValueError (send_q did not catch); sweep.py itself raises nothing.
    assert "`kinematics.ik` raises ValueError, `send_q` did not catch" in DOC
    assert re.findall(r"\b\w*(?:Error|Exception)\b",DOC)==["ValueError"]
    assert len(re.findall(r"(?i)\braise[sd]?\b",DOC))==4
def test_measured_anchors_kept():
    assert "MEASURED-VERIFIED 12/12 by Dash's" in DOC and "cycle 10.36 s/cube" in DOC and "saturation 0.79%" in DOC
    assert "13.0 cubes/min claim are withdrawn" in DOC
