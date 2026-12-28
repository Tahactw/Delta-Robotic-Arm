"""1844 sweep.py call keyword-argument names vs THROUGHPUT.md (static).
AST/text only; target never imported/executed.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
def _calls():
    rows=[]
    for n in ast.walk(TREE):
        if isinstance(n,ast.Call) and n.keywords:
            rows.append((n.lineno,n.col_offset,ast.unparse(n.func),tuple(k.arg for k in n.keywords)))
    return [(f,ks) for _,_,f,ks in sorted(rows)]
CALLS=_calls();NAMES=[k for _,ks in CALLS for k in ks]
def test_exact_calls_with_keywords(): assert CALLS==[('os.makedirs', ('exist_ok',)), ('open', ('newline',)), ('csv.DictWriter', ('fieldnames',)), ('row.update', ('status', 'failures', 'wall_s')), ('print', ('flush',)), ('os.makedirs', ('exist_ok',)), ('json.dump', ('indent',)), ('subprocess.run', ('cwd', 'env', 'check', 'capture_output', 'text')), ('subprocess.run', ('cwd', 'env', 'check', 'capture_output', 'text')), ('subprocess.run', ('cwd', 'env', 'check', 'capture_output', 'text', 'timeout')), ('row.update', ('status', 'verified', 'verified_pct', 'failures', 'sim_time_s', 'cycle_s_per_cube', 'torque_saturation_pct', 'closure_error_mm')), ('print', ('flush',)), ('run_point', ('n_colors', 'force')), ('max', ('key',)), ('argparse.ArgumentParser', ('description',)), ('ap.add_argument', ('action',)), ('ap.add_argument', ('action',)), ('ap.add_argument', ('action', 'help')), ('ap.add_argument', ('action', 'help')), ('ap.add_argument', ('type', 'default')), ('ap.add_argument', ('type', 'default', 'choices')), ('ap.add_argument', ('type', 'default')), ('ap.add_argument', ('type', 'default')), ('ap.add_argument', ('type', 'default')), ('ap.add_argument', ('default',))]
def test_exact_keyword_names_in_order(): assert NAMES==['exist_ok', 'newline', 'fieldnames', 'status', 'failures', 'wall_s', 'flush', 'exist_ok', 'indent', 'cwd', 'env', 'check', 'capture_output', 'text', 'cwd', 'env', 'check', 'capture_output', 'text', 'cwd', 'env', 'check', 'capture_output', 'text', 'timeout', 'status', 'verified', 'verified_pct', 'failures', 'sim_time_s', 'cycle_s_per_cube', 'torque_saturation_pct', 'closure_error_mm', 'flush', 'n_colors', 'force', 'key', 'description', 'action', 'action', 'action', 'help', 'action', 'help', 'type', 'default', 'type', 'default', 'choices', 'type', 'default', 'type', 'default', 'type', 'default', 'default']
def test_exact_keyword_name_set_and_star_star():
    assert {k for k in NAMES if k}=={'status', 'timeout', 'closure_error_mm', 'torque_saturation_pct', 'verified', 'sim_time_s', 'cycle_s_per_cube', 'text', 'default', 'choices', 'help', 'failures', 'newline', 'cwd', 'verified_pct', 'key', 'action', 'indent', 'check', 'type', 'fieldnames', 'env', 'force', 'exist_ok', 'capture_output', 'wall_s', 'description', 'flush', 'n_colors'}
    assert NAMES.count(None)==0
def test_doc_keyword_anchors_divergence():
    assert re.findall(r"(?i)\bkeyword\w*\b",DOC)==[]
    assert re.findall(r"(?i)\bkwargs?\b",DOC)==[]
def test_value_anchors_kept():
    assert "12/12" in DOC and "cycle 10.36" in DOC and "saturation 0.79%" in DOC and "13.0" in DOC
