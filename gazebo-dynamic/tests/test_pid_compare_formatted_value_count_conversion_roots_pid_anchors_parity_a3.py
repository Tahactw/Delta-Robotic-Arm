"""2836 pid_compare.py formatted-value count/conversion roots vs PID.md (static).
AST/text only; target never imported/executed. Count/roots are AST
FormattedValue nodes, conversion ints (-1 none, 114='r'), format-spec
presence and value-type names; documented set is exact pid-compare
formatted-value anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.FormattedValue)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,x.conversion,x.format_spec is not None,type(x.value).__name__) for x in NODES]
EXPECTED_ROWS=[(89, -1, False, 'Name'), (117, -1, False, 'Name'), (117, -1, False, 'Name'), (139, -1, True, 'Subscript'), (150, -1, False, 'Name'), (150, -1, False, 'Name'), (156, -1, False, 'Name')]
def test_exact_formatted_value_count(): assert len(NODES)==7
def test_exact_formatted_value_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_conversion_counts(): assert dict(sorted(collections.Counter(r[1] for r in ROWS).items()))=={-1: 7}
def test_exact_format_spec_and_value_type_counts():
    assert sum(r[2] for r in ROWS)==1
    assert dict(sorted(collections.Counter(r[3] for r in ROWS).items()))=={'Name': 6, 'Subscript': 1}
    assert sorted(set(r[3] for r in ROWS))==['Name', 'Subscript']
def test_doc_formatted_value_anchors_and_values():
    assert re.findall(r'(?i)formatted[- ]value',DOC)==[]
    assert 'pid-compare formatted-value' not in DOC.lower()
    assert re.findall(r'(?i)\bformatted\w*\b',DOC)==[]
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
