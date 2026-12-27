"""1716 sweep.py comprehension target variable names vs THROUGHPUT.md anchors (static).
AST/text only; target never imported/executed. Measured anchors are Dash gate record, not re-measured.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/sweep.py").read_text()
DOC = (ROOT / "gazebo-dynamic/THROUGHPUT.md").read_text()
TREE = ast.parse(SRC)
def _comps():
    out = []
    for node in ast.walk(TREE):
        if isinstance(node, (ast.ListComp, ast.SetComp, ast.DictComp, ast.GeneratorExp)):
            gens = tuple((tuple(x.id for x in ast.walk(g.target) if isinstance(x, ast.Name)), g.is_async, len(g.ifs)) for g in node.generators)
            out.append((node.lineno, node.col_offset, type(node).__name__, gens))
    return [(t, g) for _, _, t, g in sorted(out)]
COMPS = _comps()
TARGETS = [t for _, gens in COMPS for names, _, _ in gens for t in names]
EXPECTED = [('ListComp', ((('belt', 'mass', 'gap'), 0, 0),)), ('ListComp', ((('r',), 0, 1),)), ('ListComp', ((('b', 'm'), 0, 0),)), ('ListComp', ((('r',), 0, 1),))]

def test_exact_comprehension_kinds_and_generators():
    assert COMPS == EXPECTED
    assert sorted({t for t, _ in COMPS}) == ['ListComp']
def test_exact_target_names_in_order():
    assert TARGETS == ['belt', 'mass', 'gap', 'r', 'b', 'm', 'r']
def test_exact_target_name_set():
    assert sorted(set(TARGETS)) == ['b', 'belt', 'gap', 'm', 'mass', 'r']
    assert len(COMPS) == 4
def test_doc_has_no_comprehension_anchors():
    # Code-only divergence: comprehensions exist, doc documents none.
    assert not re.search(r"(?i)comprehension", DOC)
    assert COMPS != []
def test_value_anchors_kept():
    assert "BELTS = (0.100, 0.150, 0.200)" in SRC and "GAPS = (4.6, 7.57, 9.0, 11.0)" in SRC
    assert DOC.count("12/12") == 2 and DOC.count("10.36") == 2 and DOC.count("0.79%") == 2 and DOC.count("13.0") == 1
