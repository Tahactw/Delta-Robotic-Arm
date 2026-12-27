"""#1086 sweep.py output columns vs analytic_matrix.csv header (static)."""
import ast, csv, pathlib
ROOT=pathlib.Path(__file__).resolve().parents[2]
SWEEP=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text()
SCEN=(ROOT/"gazebo-dynamic/scripts/scenario.py").read_text()
ROWS=list(csv.DictReader((ROOT/"gazebo-dynamic/results/analytic_matrix.csv").open()))
HEADER=list(ROWS[0])
def analytic_keys():
    tree=ast.parse(SCEN)
    for node in ast.walk(tree):
        if isinstance(node,ast.FunctionDef) and node.name=="analytic_point":
            for sub in ast.walk(node):
                if isinstance(sub,ast.Return) and isinstance(sub.value,ast.Dict):
                    return [k.value for k in sub.value.keys]
    raise AssertionError("analytic_point return dict not found")
def test_header_exact_19_and_rows():
    assert HEADER==["source","belt_speed_mm_s","cube_mass_g","arrival_gap_s","speed_scale","spacing_mm","cubes","cycle_s","pick_window_s","max_throughput_cubes_per_min","stream_length_m","belt_length_m","suction_cap_n","payload_weight_n","suction_margin_x","payload_torque_increment_nm","torque_cap_nm","feasible_analytic","binding_constraints"]
    assert len(ROWS)==48 and {r["source"] for r in ROWS}=={"analytic_model_not_gazebo"}
def test_scenario_dict_keys_equal_header_in_order():
    assert analytic_keys()==HEADER
def test_sweep_derives_fields_from_row_keys_no_literal_header():
    assert "fields = list(rows[0].keys()) if rows else []" in SWEEP
    assert "csv.DictWriter(fh, fieldnames=fields)" in SWEEP
    # divergence: sweep.py itself names only these two output columns literally
    named=[c for c in HEADER if f'"{c}"' in SWEEP or f"['{c}']" in SWEEP or f'["{c}"]' in SWEEP]
    assert named==["source","belt_speed_mm_s","cube_mass_g","arrival_gap_s","cubes","feasible_analytic","binding_constraints"]  # docstring/env-key mentions, not a header literal
def test_analytic_rows_built_from_scenario_point():
    assert "rows = [sc_mod.analytic_point(belt, mass, gap)" in SWEEP
    assert "write_csv(out, rows)" in SWEEP
    assert '"analytic_matrix.csv" if args.analytic else "sweep.csv"' in SWEEP
def test_torque_cap_column_anchor():
    assert {r["torque_cap_nm"] for r in ROWS}=={"1.4"}
    assert "TORQUE_CAP_NM" in SCEN and '"torque_cap_nm": TORQUE_CAP_NM' in SCEN
    assert {r["cubes"] for r in ROWS}=={"12"}
