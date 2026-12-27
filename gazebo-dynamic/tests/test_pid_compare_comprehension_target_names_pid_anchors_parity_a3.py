"""1714 pid_compare.py comprehension target variable names vs PID.md anchors (static).
AST/text only; target never imported/executed. Bench analytic; PD seed 42 not claimed.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/pid_compare.py").read_text()
DOC = (ROOT / "gazebo-dynamic/PID.md").read_text()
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
EXPECTED = [('GeneratorExp', ((('t', 'qq', 'e', '_'), 0, 1),)), ('ListComp', ((('t', 'qq', 'e', '_'), 0, 1),)), ('GeneratorExp', ((('_', 'qq', '_', '_'), 0, 0),)), ('GeneratorExp', ((('_', '_', 'e', '_'), 0, 0),)), ('GeneratorExp', ((('_', '_', '_', 'tau'), 0, 0),)), ('GeneratorExp', ((('_', '_', '_', 'tau'), 0, 0),)), ('ListComp', ((('x',), 0, 1),)), ('ListComp', ((('x',), 0, 0),)), ('ListComp', ((('x',), 0, 0), (('i',), 0, 0))), ('GeneratorExp', ((('t',), 0, 0),)), ('GeneratorExp', ((('x',), 0, 0),)), ('GeneratorExp', ((('x',), 0, 0),)), ('GeneratorExp', ((('x',), 0, 0),)), ('ListComp', ((('ki',), 0, 0),)), ('ListComp', ((('c',), 0, 0),)), ('ListComp', ((('r',), 0, 0),)), ('ListComp', ((('r',), 0, 0),)), ('ListComp', ((('r',), 0, 0),)), ('ListComp', ((('r',), 0, 0),))]

def test_exact_comprehension_kinds_and_generators():
    assert COMPS == EXPECTED
    assert sorted({t for t, _ in COMPS}) == ['GeneratorExp', 'ListComp']
def test_exact_target_names_in_order():
    assert TARGETS == ['t', 'qq', 'e', '_', 't', 'qq', 'e', '_', '_', 'qq', '_', '_', '_', '_', 'e', '_', '_', '_', '_', 'tau', '_', '_', '_', 'tau', 'x', 'x', 'x', 'i', 't', 'x', 'x', 'x', 'ki', 'c', 'r', 'r', 'r', 'r']
def test_exact_target_name_set():
    assert sorted(set(TARGETS)) == ['_', 'c', 'e', 'i', 'ki', 'qq', 'r', 't', 'tau', 'x']
    assert len(COMPS) == 19
def test_doc_has_no_comprehension_anchors():
    # Code-only divergence: comprehensions exist, doc documents none.
    assert not re.search(r"(?i)comprehension", DOC)
    assert COMPS != []
def test_value_anchors_kept():
    assert "KP, KD, KI_PID = 8.0, 0.55, 1.2" in SRC and "INTEGRAL_CLAMP = 0.03" in SRC
    assert DOC.count("ki=1.2") == 1 and DOC.count("1.40") == 5
