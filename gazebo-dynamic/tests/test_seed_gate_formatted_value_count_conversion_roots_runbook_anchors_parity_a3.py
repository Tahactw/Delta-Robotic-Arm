"""2837 seed_gate.py formatted-value count/conversion roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Count/roots are AST
FormattedValue nodes, conversion ints (-1 none, 114='r'), format-spec
presence and value-type names; documented set is exact seed-gate
formatted-value anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.FormattedValue)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,x.conversion,x.format_spec is not None,type(x.value).__name__) for x in NODES]
EXPECTED_ROWS=[(105, -1, False, 'Name'), (105, -1, False, 'Name'), (105, 114, False, 'Name'), (111, -1, False, 'Name'), (113, -1, False, 'Name'), (113, -1, False, 'Name'), (117, -1, False, 'Name'), (117, -1, False, 'Name'), (119, -1, False, 'Name'), (122, -1, False, 'Name'), (122, 114, False, 'Name'), (122, -1, False, 'Name'), (127, -1, False, 'Name'), (127, -1, False, 'Name'), (130, -1, False, 'Name'), (130, -1, False, 'Name'), (130, -1, False, 'Name'), (130, -1, False, 'Name'), (138, -1, False, 'Name'), (138, -1, False, 'Name'), (138, -1, False, 'Name'), (138, 114, False, 'Name'), (140, -1, False, 'Name'), (140, -1, False, 'Name'), (140, -1, False, 'Name'), (140, 114, False, 'Name'), (146, -1, False, 'Name'), (148, -1, False, 'Name'), (148, -1, False, 'Name'), (156, -1, False, 'Name'), (156, -1, False, 'Call'), (159, -1, False, 'Name'), (159, -1, False, 'Call'), (169, -1, False, 'Name'), (169, -1, False, 'Name'), (171, -1, False, 'Name'), (203, -1, False, 'Name'), (203, -1, False, 'Name'), (203, -1, True, 'Name'), (203, -1, False, 'Name'), (203, -1, False, 'Name'), (203, -1, True, 'Name'), (203, -1, False, 'Name'), (210, -1, False, 'Name'), (219, -1, True, 'Attribute'), (220, -1, True, 'Attribute'), (221, -1, True, 'Attribute'), (222, -1, True, 'Attribute'), (222, -1, True, 'Attribute'), (225, -1, True, 'Constant'), (225, -1, True, 'Constant'), (225, -1, True, 'Constant'), (225, -1, True, 'Constant'), (226, -1, True, 'Constant'), (231, -1, True, 'Attribute'), (232, -1, False, 'Attribute'), (232, -1, False, 'Attribute'), (232, -1, True, 'Attribute'), (233, -1, True, 'Attribute'), (234, -1, True, 'Attribute'), (235, -1, False, 'Attribute'), (235, -1, False, 'Attribute'), (235, -1, True, 'Attribute'), (236, -1, False, 'IfExp'), (239, -1, False, 'Name'), (241, -1, False, 'IfExp'), (241, -1, False, 'Call'), (262, -1, False, 'Name'), (266, -1, True, 'BinOp'), (266, -1, False, 'Name'), (266, -1, False, 'Name'), (267, -1, False, 'Name'), (277, -1, False, 'IfExp'), (277, -1, False, 'Name'), (277, -1, False, 'Name'), (329, -1, False, 'IfExp'), (342, 114, False, 'Name'), (342, 114, False, 'Name'), (391, -1, False, 'Name'), (391, -1, False, 'Name'), (408, -1, False, 'Name')]
def test_exact_formatted_value_count(): assert len(NODES)==81
def test_exact_formatted_value_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_conversion_counts(): assert dict(sorted(collections.Counter(r[1] for r in ROWS).items()))=={-1: 75, 114: 6}
def test_exact_format_spec_and_value_type_counts():
    assert sum(r[2] for r in ROWS)==18
    assert dict(sorted(collections.Counter(r[3] for r in ROWS).items()))=={'Attribute': 14, 'BinOp': 1, 'Call': 3, 'Constant': 5, 'IfExp': 4, 'Name': 54}
    assert sorted(set(r[3] for r in ROWS))==['Attribute', 'BinOp', 'Call', 'Constant', 'IfExp', 'Name']
def test_doc_formatted_value_anchors_and_values():
    assert re.findall(r'(?i)formatted[- ]value',DOC)==[]
    assert 'seed-gate formatted-value' not in DOC.lower()
    assert re.findall(r'(?i)\bformatted\w*\b',DOC)==[]
    assert 'seed_gate' not in DOC
    assert '6/6 verified' in DOC
    assert '1.40 N·m' in DOC
