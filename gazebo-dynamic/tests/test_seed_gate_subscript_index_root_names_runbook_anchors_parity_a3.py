"""1903 seed_gate.py subscript index root names vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Row = (value root, slice
node type, first Name root in slice/index or None, all slice Name roots),
Subscript nodes in source order (nested/annotation subscripts included).
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
def _roots(e): return tuple(x.id for x in ast.walk(e) if isinstance(x,ast.Name))
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.Subscript):
            vr=_roots(x.value);sr=_roots(x.slice)
            rows.append((x.lineno,x.col_offset,-x.end_col_offset,(vr[0] if vr else None,type(x.slice).__name__,sr[0] if sr else None,sr)))
    return [r for _,_,_,r in sorted(rows,key=lambda t:t[:3])]
ROWS=_rows();FLAT=[r[2] for r in ROWS]
def test_exact_count_and_slice_types():
    assert len(ROWS)==24
    assert dict(collections.Counter(r[1] for r in ROWS))=={'Name': 17, 'Tuple': 3, 'Constant': 3, 'Subscript': 1}
def test_exact_rows(): assert ROWS==[('Optional', 'Name', 'float', ('float',)), ('Optional', 'Name', 'float', ('float',)), ('Optional', 'Name', 'float', ('float',)), ('Optional', 'Name', 'float', ('float',)), ('list', 'Name', 'str', ('str',)), ('tuple', 'Tuple', 'int', ('int', 'int', 'int')), ('tuple', 'Tuple', 'int', ('int', 'float', 'float', 'int', 'float')), ('list', 'Name', 'float', ('float',)), ('Sequence', 'Name', 'int', ('int',)), ('list', 'Name', 'SeedResult', ('SeedResult',)), ('list', 'Name', 'SeedResult', ('SeedResult',)), ('Sequence', 'Name', 'float', ('float',)), ('Sequence', 'Name', 'float', ('float',)), ('Optional', 'Name', 'str', ('str',)), ('list', 'Name', 'str', ('str',)), ('tuple', 'Tuple', 'str', ('str', 'list', 'str')), ('list', 'Name', 'str', ('str',)), ('results', 'Constant', None, ()), ('results', 'Constant', None, ()), ('list', 'Name', 'int', ('int',)), ('list', 'Name', 'int', ('int',)), ('__doc__', 'Constant', None, ()), ('Optional', 'Subscript', 'Iterable', ('Iterable', 'str')), ('Iterable', 'Name', 'str', ('str',))]
def test_exact_flat_index_root_order(): assert FLAT==['float', 'float', 'float', 'float', 'str', 'int', 'int', 'float', 'int', 'SeedResult', 'SeedResult', 'float', 'float', 'str', 'str', 'str', 'str', None, None, 'int', 'int', None, 'Iterable', 'str']
def test_exact_index_root_set_and_none_count():
    assert {x for x in FLAT if x}==set(['Iterable', 'SeedResult', 'float', 'int', 'str'])
    assert FLAT.count(None)==3
def test_doc_subscript_anchors_and_values():
    assert re.findall(r"(?i)subscript\w*",DOC)==[]
    assert "seed-gate subscript" not in DOC.lower()
    assert "seed_gate" not in DOC
    assert "1.40" in DOC and "6/6" in DOC
