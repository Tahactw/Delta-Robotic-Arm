"""1813 seed_gate.py raise-statement exception type names vs RUNBOOK.md (static).
AST/text only; target never imported/executed.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)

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

EXPECTED=[("DataError","DataError",False),("DataError","DataError",False),("DataError","DataError",True),("DataError","DataError",False),("DataError","DataError",False),("DataError","DataError",False),("DataError","DataError",False),("DataError","DataError",False),("DataError","DataError",False),("DataError","DataError",False),("DataError","DataError",False),("DataError","DataError",False),("DataError","DataError",True),("DataError","DataError",False),("DataError","DataError",False),("DataError","DataError",False),("DataError","DataError",False),("DataError","DataError",False),("SystemExit","SystemExit",False)]
def test_exact_raise_statements(): assert RAISES==EXPECTED
def test_exact_raise_root_names():
    assert [r for _,r,_ in RAISES]==["DataError"]*18+["SystemExit"]
    assert {r for _,r,_ in RAISES}=={"DataError","SystemExit"}
def test_raise_causes_and_dataerror_base():
    assert [c for _,_,c in RAISES].count(True)==2
    cls=[n for n in TREE.body if isinstance(n,ast.ClassDef) and n.name=="DataError"]
    assert len(cls)==1 and [ast.unparse(b) for b in cls[0].bases]==["Exception"]
def test_doc_raise_anchors_divergence():
    # Code-only: RUNBOOK has no raise anchor, never names seed_gate/DataError; sole exception token is ModuleNotFoundError.
    assert re.findall(r"(?i)\braise[sd]?\b",DOC)==[]
    assert re.findall(r"\b\w*(?:Error|Exception)\b",DOC)==["ModuleNotFoundError"]
    assert "seed_gate" not in DOC and "DataError" not in DOC and "SystemExit" not in DOC
def test_value_anchors_kept():
    assert "1.40 N·m" in DOC and "6/6 verified" in DOC
