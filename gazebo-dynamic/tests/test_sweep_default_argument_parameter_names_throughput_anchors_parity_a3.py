"""1784 sweep.py default-argument parameter names vs THROUGHPUT.md anchors (static).
AST/text only; target never imported/executed. Measured anchors are Dash gate record, not re-measured.
"""
import ast, pathlib, re
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = (ROOT / "gazebo-dynamic/scripts/sweep.py").read_text()
DOC = (ROOT / "gazebo-dynamic/THROUGHPUT.md").read_text()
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
    ('run_point', (('n_colors', '4'), ('force', 'False')), ()),
    ('main', (('argv', 'None'),), ()),
]
def test_exact_default_argument_signatures():
    assert DEFAULTS == EXPECTED
def test_exact_default_parameter_names_in_order():
    assert NAMES == ['n_colors', 'force', 'argv']
def test_exact_default_name_set_and_function_count():
    assert sorted(set(NAMES)) == ['argv', 'force', 'n_colors'] and len(DEFAULTS) == 2
    funcs = [n for n in ast.walk(TREE) if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))]
    assert len(funcs) == 6
def test_doc_default_anchors_do_not_name_parameters():
    # Divergence: doc default(s) 7x (validated scene/world/cubes); only force is anchored, as CLI --force x2, never n_colors/argv/run_point.
    assert len(re.findall(r"(?i)\bdefault", DOC)) == 7
    assert DOC.count('--force') == 2
    for name in ('n_colors', 'argv', 'run_point'):
        assert name not in DOC
def test_value_anchors_kept():
    assert "BELTS = (0.100, 0.150, 0.200)" in SRC and "GAPS = (4.6, 7.57, 9.0, 11.0)" in SRC
    assert DOC.count("12/12") == 2 and DOC.count("10.36") == 2 and DOC.count("0.79%") == 2 and DOC.count("13.0") == 1
