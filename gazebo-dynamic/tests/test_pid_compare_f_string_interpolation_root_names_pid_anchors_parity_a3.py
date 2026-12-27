"""1872 pid_compare.py f-string interpolation root names vs PID.md (static).
AST/text only; target never imported/executed. Root = first Name in each
FormattedValue expression (None for constant-only); nested format-spec
JoinedStr nodes included (empty root tuple).
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
def _root(e):
    for x in ast.walk(e):
        if isinstance(x,ast.Name): return x.id
    return None
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.JoinedStr):
            vals=[v for v in x.values if isinstance(v,ast.FormattedValue)]
            rows.append((x.lineno,x.col_offset,tuple(_root(v.value) for v in vals)))
    return [t for _,_,t in sorted(rows)]
ROWS=_rows();FLAT=[x for t in ROWS for x in t]
def test_exact_counts(): assert (len(ROWS),len(FLAT))==(6, 7)
def test_exact_root_tuples_per_joined_str(): assert ROWS==[('i',), ('name', 'payload'), ('m',), (), ('name', 'payload'), ('payload',)]
def test_exact_flat_root_order(): assert FLAT==['i', 'name', 'payload', 'm', 'name', 'payload', 'payload']
def test_exact_root_set_and_none_count():
    assert {x for x in FLAT if x}=={'m', 'i', 'name', 'payload'}
    assert FLAT.count(None)==0
def test_doc_f_string_anchors_and_values():
    assert re.findall(r"(?i)f[-_ ]?string\w*",DOC)==[]
    assert re.findall(r"(?i)joinedstr\w*",DOC)==[]
    assert "kp=8, kd=0.55, ki=1.2" in DOC and "hard cap 1.40" in DOC and "±0.03" in DOC
    assert "PD seed 42 | interrupted by VM restart, not claimed" in DOC
