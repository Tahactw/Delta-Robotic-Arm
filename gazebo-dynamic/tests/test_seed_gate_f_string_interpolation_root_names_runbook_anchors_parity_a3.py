"""1873 seed_gate.py f-string interpolation root names vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Root = first Name in each
FormattedValue expression (None for constant-only); nested format-spec
JoinedStr nodes included (empty root tuple).
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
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
def test_exact_counts(): assert (len(ROWS),len(FLAT))==(50, 81)
def test_exact_root_tuples_per_joined_str(): assert ROWS==[('path', 'key', 'value'), ('seed',), ('seed', 'path'), ('path', 'exc'), ('path',), ('path', 'file_seed', 'seed'), ('path', 'cubes'), ('path', 'name', 'value', 'cubes'), ('path', 'row_number', 'column', 'raw'), ('path', 'row_number', 'column', 'raw'), ('seed',), ('seed', 'path'), ('path', 'fieldnames'), ('path', 'fieldnames'), ('path', 'exc'), ('path',), ('seed', 'name', 'value', 'unit', 'operator', 'limit', 'unit'), (), (), ('results_dir',), ('thresholds', 'thresholds', 'thresholds', 'thresholds', 'thresholds'), (), (), (), (), (), (None, None, None, None, None), (), (), (), (), (), ('r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r'), (), (), (), (), (), ('failure',), ('overall', 'len'), ('seed',), ('i', 'tau', 'cl'), (), ('seed',), ('condition', 'name'), ('detail',), ('failures',), ('part', 'raw'), ('name', 'value'), ('exc',)]
def test_exact_flat_root_order(): assert FLAT==['path', 'key', 'value', 'seed', 'seed', 'path', 'path', 'exc', 'path', 'path', 'file_seed', 'seed', 'path', 'cubes', 'path', 'name', 'value', 'cubes', 'path', 'row_number', 'column', 'raw', 'path', 'row_number', 'column', 'raw', 'seed', 'seed', 'path', 'path', 'fieldnames', 'path', 'fieldnames', 'path', 'exc', 'path', 'seed', 'name', 'value', 'unit', 'operator', 'limit', 'unit', 'results_dir', 'thresholds', 'thresholds', 'thresholds', 'thresholds', 'thresholds', None, None, None, None, None, 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'r', 'failure', 'overall', 'len', 'seed', 'i', 'tau', 'cl', 'seed', 'condition', 'name', 'detail', 'failures', 'part', 'raw', 'name', 'value', 'exc']
def test_exact_root_set_and_none_count():
    assert {x for x in FLAT if x}=={'row_number', 'cubes', 'file_seed', 'r', 'key', 'limit', 'value', 'tau', 'failures', 'part', 'path', 'name', 'thresholds', 'len', 'cl', 'unit', 'results_dir', 'column', 'i', 'detail', 'failure', 'exc', 'seed', 'overall', 'condition', 'raw', 'fieldnames', 'operator'}
    assert FLAT.count(None)==5
def test_doc_f_string_anchors_and_values():
    assert re.findall(r"(?i)f[-_ ]?string\w*",DOC)==[]
    assert re.findall(r"(?i)joinedstr\w*",DOC)==[]
    assert "1.40 N·m" in DOC and "6/6 verified" in DOC
    assert "seed_gate" not in DOC
