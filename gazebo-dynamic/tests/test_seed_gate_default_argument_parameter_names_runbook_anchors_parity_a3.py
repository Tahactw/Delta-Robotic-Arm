"""1783 seed_gate.py default-argument parameter names vs RUNBOOK.md anchors (static).
AST/text only; target never imported/executed.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/seed_gate.py").read_text()
DOC = (ROOT / "gazebo-dynamic/RUNBOOK.md").read_text()
TREE = ast.parse(SRC)
def _defaults():
    rows = []
    for node in ast.walk(TREE):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda)):
            a = node.args; pos = a.posonlyargs + a.args
            pd = tuple((p.arg, ast.unparse(d)) for p, d in zip(pos[len(pos)-len(a.defaults):], a.defaults)) if a.defaults else ()
            kd = tuple((p.arg, ast.unparse(d)) for p, d in zip(a.kwonlyargs, a.kw_defaults) if d is not None)
            if pd or kd:
                rows.append((node.lineno, node.col_offset, getattr(node, "name", "<lambda>"), pd, kd))
    return [(name, pd, kd) for _, _, name, pd, kd in sorted(rows)]
DEFAULTS = _defaults()
NAMES = [n for _, pd, kd in DEFAULTS for n, _ in pd + kd]
EXPECTED = [
    ('_write_fixture', (('seed', '7'),), (('cubes', '6'), ('sorted_cubes', '6'), ('verified', '6'), ('closure', '(0.2, 0.3, 0.4)'), ('taus', '(0.1, 0.2, 0.3)'), ('result_text', 'None'), ('write_result', 'True'), ('write_log', 'True'))),
    ('check', (('detail', "''"),), ()),
    ('main', (('argv', 'None'),), ()),
]
def test_exact_default_argument_signatures():
    assert DEFAULTS == EXPECTED
def test_exact_default_parameter_names_in_order():
    assert NAMES == ['seed', 'cubes', 'sorted_cubes', 'verified', 'closure', 'taus', 'result_text', 'write_result', 'write_log', 'detail', 'argv']
def test_exact_default_name_set_and_function_count():
    assert sorted(set(NAMES)) == sorted(NAMES) and len(NAMES) == 11 and len(DEFAULTS) == 3
    funcs = [n for n in ast.walk(TREE) if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))]
    assert len(funcs) == 15
def test_doc_has_no_default_or_seed_gate_anchors():
    # Code-only divergence: defaults exist, RUNBOOK documents none and never names seed_gate.
    assert not re.search(r"(?i)\bdefault", DOC)
    assert "seed_gate" not in DOC
def test_value_anchors_kept():
    assert "DEFAULT_CAP = 1.40" in SRC or "1.40" in SRC
    assert "1.40" in DOC and "6/6" in DOC
