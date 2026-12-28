"""2838 sweep.py formatted-value count/conversion roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Count/roots are AST
FormattedValue nodes, conversion ints (-1 none, 114='r'), format-spec
presence and value-type names; documented set is exact sweep
formatted-value anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.FormattedValue)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,x.conversion,x.format_spec is not None,type(x.value).__name__) for x in NODES]
EXPECTED_ROWS=[(69, -1, False, 'Name'), (69, -1, False, 'Call'), (77, -1, False, 'Call'), (77, -1, False, 'Call'), (102, -1, False, 'Name'), (103, -1, False, 'Attribute'), (110, -1, False, 'Name'), (173, -1, False, 'Attribute'), (173, -1, False, 'Name')]
def test_exact_formatted_value_count(): assert len(NODES)==9
def test_exact_formatted_value_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_conversion_counts(): assert dict(sorted(collections.Counter(r[1] for r in ROWS).items()))=={-1: 9}
def test_exact_format_spec_and_value_type_counts():
    assert sum(r[2] for r in ROWS)==0
    assert dict(sorted(collections.Counter(r[3] for r in ROWS).items()))=={'Attribute': 2, 'Call': 3, 'Name': 4}
    assert sorted(set(r[3] for r in ROWS))==['Attribute', 'Call', 'Name']
def test_doc_formatted_value_anchors_and_values():
    assert re.findall(r'(?i)formatted[- ]value',DOC)==[]
    assert 'sweep formatted-value' not in DOC.lower()
    assert re.findall(r'(?i)\bformatted\w*\b',DOC)==[]
    assert '12/12 verified' in DOC
    assert 'cycle 10.36 s/cube' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
