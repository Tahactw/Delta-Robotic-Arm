"""1874 sweep.py f-string interpolation root names vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Root = first Name in each
FormattedValue expression (None for constant-only); nested format-spec
JoinedStr nodes included (empty root tuple).
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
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
def test_exact_counts(): assert (len(ROWS),len(FLAT))==(5, 9)
def test_exact_root_tuples_per_joined_str(): assert ROWS==[('path', 'len'), ('len', 'len'), ('per_color', 'sc_mod'), ('exc',), ('type', 'exc')]
def test_exact_flat_root_order(): assert FLAT==['path', 'len', 'len', 'len', 'per_color', 'sc_mod', 'exc', 'type', 'exc']
def test_exact_root_set_and_none_count():
    assert {x for x in FLAT if x}=={'exc', 'len', 'per_color', 'sc_mod', 'type', 'path'}
    assert FLAT.count(None)==0
def test_doc_f_string_anchors_and_values():
    assert re.findall(r"(?i)f[-_ ]?string\w*",DOC)==[]
    assert re.findall(r"(?i)joinedstr\w*",DOC)==[]
    assert "MEASURED-VERIFIED 12/12" in DOC and "cycle 10.36 s/cube" in DOC and "saturation 0.79%" in DOC
    assert "13.0 cubes/min claim are withdrawn" in DOC
