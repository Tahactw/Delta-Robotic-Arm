"""#1016 analytic_matrix.csv header vs octave metrics_table.md anchors (static)."""
import csv, pathlib
ROOT=pathlib.Path(__file__).resolve().parents[2]
CSV=ROOT/"gazebo-dynamic/results/analytic_matrix.csv"
MD=ROOT/"octave-pid-a/metrics_table.md"
def load(): return list(csv.DictReader(CSV.open())),MD.read_text()
def test_header_exact_19():
 rows,_=load(); assert list(rows[0])==["source","belt_speed_mm_s","cube_mass_g","arrival_gap_s","speed_scale","spacing_mm","cubes","cycle_s","pick_window_s","max_throughput_cubes_per_min","stream_length_m","belt_length_m","suction_cap_n","payload_weight_n","suction_margin_x","payload_torque_increment_nm","torque_cap_nm","feasible_analytic","binding_constraints"]
def test_rows_analytic_labelled():
 rows,md=load(); assert len(rows)==48; assert {r["source"] for r in rows}=={"analytic_model_not_gazebo"}; assert "analytic" in md and "not measured" in md
def test_torque_cap_anchor():
 rows,md=load(); assert {r["torque_cap_nm"] for r in rows}=={"1.4"}; assert "1.40" in md
def test_feasible_split():
 rows,_=load(); assert sum(r["feasible_analytic"]=="True" for r in rows)==12; assert sum(r["feasible_analytic"]=="False" for r in rows)==36
def test_md_column_anchors_divergence():
 rows,md=load()
 # metrics_table columns are metric/PID/PD, disjoint from analytic_matrix columns except none shared
 assert "| metric | PID ki=1.2 | PD ki=0 |" in md
 assert not (set(rows[0]) & {"metric","PID ki=1.2","PD ki=0"})
 assert "Layer B" in md and "do not mix" in md
