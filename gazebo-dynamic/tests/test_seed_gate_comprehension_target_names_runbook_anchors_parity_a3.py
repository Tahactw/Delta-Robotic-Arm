"""1715 seed_gate.py comprehension target variable names vs RUNBOOK.md anchors (static).
AST/text only; target never imported/executed. Cap 1.40/6/6 anchors kept; seed_gate unnamed in RUNBOOK.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/seed_gate.py").read_text()
DOC = (ROOT / "gazebo-dynamic/RUNBOOK.md").read_text()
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
EXPECTED = [('ListComp', ((('c',), 0, 1),)), ('ListComp', ((('column',), 0, 0),)), ('GeneratorExp', ((('tau',), 0, 0),)), ('ListComp', ((('seed',), 0, 0),)), ('GeneratorExp', ((('r',), 0, 0),)), ('GeneratorExp', ((('m',), 0, 0),)), ('GeneratorExp', ((('m',), 0, 0),)), ('GeneratorExp', ((('m',), 0, 0),)), ('GeneratorExp', ((('m',), 0, 0),)), ('GeneratorExp', ((('s',), 0, 0),)), ('ListComp', ((('r',), 0, 0),)), ('GeneratorExp', ((('r',), 0, 0),)), ('GeneratorExp', ((('r',), 0, 0),))]

def test_exact_comprehension_kinds_and_generators():
    assert COMPS == EXPECTED
    assert sorted({t for t, _ in COMPS}) == ['GeneratorExp', 'ListComp']
def test_exact_target_names_in_order():
    assert TARGETS == ['c', 'column', 'tau', 'seed', 'r', 'm', 'm', 'm', 'm', 's', 'r', 'r', 'r']
def test_exact_target_name_set():
    assert sorted(set(TARGETS)) == ['c', 'column', 'm', 'r', 's', 'seed', 'tau']
    assert len(COMPS) == 13
def test_doc_has_no_comprehension_anchors():
    # Code-only divergence: comprehensions exist, doc documents none.
    assert not re.search(r"(?i)comprehension", DOC)
    assert COMPS != []
def test_value_anchors_kept():
    assert "DEFAULT_SEEDS = (7, 42)" in SRC and "DEFAULT_CAP = 1.40" in SRC
    assert DOC.count("1.40") == 2 and DOC.count("6/6") == 3 and "seed_gate" not in DOC
