"""1843 seed_gate.py call keyword-argument names vs RUNBOOK.md (static).
AST/text only; target never imported/executed.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
def _calls():
    rows=[]
    for n in ast.walk(TREE):
        if isinstance(n,ast.Call) and n.keywords:
            rows.append((n.lineno,n.col_offset,ast.unparse(n.func),tuple(k.arg for k in n.keywords)))
    return [(f,ks) for _,_,f,ks in sorted(rows)]
CALLS=_calls();NAMES=[k for _,ks in CALLS for k in ks]
def test_exact_calls_with_keywords(): assert CALLS==[('field', ('default_factory',)), ('path.read_text', ('encoding',)), ('path.open', ('newline', 'encoding', 'errors')), ('enumerate', ('start',)), ('SeedResult', ('seed', 'cubes', 'sorted_cubes', 'verified', 'pick_success_pct', 'log_rows', 'closure_mean_mm', 'closure_max_mm', 'saturation_pct', 'saturated_rows')), ("(directory / f'run_result_seed{seed}.json').write_text", ('encoding',)), ("(directory / f'control_log_seed{seed}.csv').write_text", ('encoding',)), ('_write_fixture', (None,)), ('outcome', ('verified',)), ('outcome', ('closure',)), ('outcome', ('closure',)), ('outcome', ('taus',)), ('outcome', ('write_result',)), ('outcome', ('write_log',)), ('outcome', ('result_text',)), ('outcome', ('result_text',)), ('outcome', ('closure',)), ('outcome', ('taus',)), ('outcome', ('verified',)), ('_write_fixture', ('verified',)), ('argparse.ArgumentParser', ('description',)), ('parser.add_argument', ('nargs', 'help')), ('parser.add_argument', ('default', 'help')), ('parser.add_argument', ('action', 'help')), ('parser.add_argument', ('action', 'help')), ('parser.add_argument', ('type', 'default', 'help')), ('parser.add_argument', ('type', 'default', 'help')), ('parser.add_argument', ('type', 'default', 'help')), ('parser.add_argument', ('type', 'default', 'help')), ('parser.add_argument', ('type', 'default', 'help')), ('Thresholds', ('min_pick_success_pct', 'max_closure_mean_mm', 'max_closure_max_mm', 'max_saturation_pct', 'cap')), ('print', ('file',)), ('print', ('file',)), ('print', ('file',)), ('print', ('file',)), ('json.dumps', ('indent',))]
def test_exact_keyword_names_in_order(): assert NAMES==['default_factory', 'encoding', 'newline', 'encoding', 'errors', 'start', 'seed', 'cubes', 'sorted_cubes', 'verified', 'pick_success_pct', 'log_rows', 'closure_mean_mm', 'closure_max_mm', 'saturation_pct', 'saturated_rows', 'encoding', 'encoding', None, 'verified', 'closure', 'closure', 'taus', 'write_result', 'write_log', 'result_text', 'result_text', 'closure', 'taus', 'verified', 'verified', 'description', 'nargs', 'help', 'default', 'help', 'action', 'help', 'action', 'help', 'type', 'default', 'help', 'type', 'default', 'help', 'type', 'default', 'help', 'type', 'default', 'help', 'type', 'default', 'help', 'min_pick_success_pct', 'max_closure_mean_mm', 'max_closure_max_mm', 'max_saturation_pct', 'cap', 'file', 'file', 'file', 'file', 'indent']
def test_exact_keyword_name_set_and_star_star():
    assert {k for k in NAMES if k}=={'start', 'closure_mean_mm', 'file', 'cap', 'errors', 'verified', 'closure_max_mm', 'max_saturation_pct', 'closure', 'taus', 'saturated_rows', 'max_closure_mean_mm', 'cubes', 'sorted_cubes', 'encoding', 'default', 'min_pick_success_pct', 'help', 'write_log', 'newline', 'action', 'pick_success_pct', 'indent', 'max_closure_max_mm', 'type', 'result_text', 'log_rows', 'nargs', 'seed', 'write_result', 'description', 'saturation_pct', 'default_factory'}
    assert NAMES.count(None)==1
def test_doc_keyword_anchors_divergence():
    assert re.findall(r"(?i)\bkeyword\w*\b",DOC)==[]
    assert re.findall(r"(?i)\bkwargs?\b",DOC)==[]
def test_value_anchors_kept():
    assert "1.40" in DOC and "6/6" in DOC and "seed_gate" not in DOC
