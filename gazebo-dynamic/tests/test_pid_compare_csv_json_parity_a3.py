"""#1015 pid_compare.csv header vs pid_compare.json key set parity (static)."""
import csv, json, pathlib
ROOT=pathlib.Path(__file__).resolve().parents[2]
CSV=ROOT/"gazebo-dynamic/results/pid_compare.csv"
JSON=ROOT/"gazebo-dynamic/results/pid_compare.json"
def load():
 rows=list(csv.DictReader(CSV.open())); return rows,json.loads(JSON.read_text())
def test_header_exact():
 rows,_=load(); assert list(rows[0])==["case","overshoot_pct","settling_s","ss_error_mrad","rms_error_mrad","peak_torque_nm","rms_torque_nm","saturation_pct"]
def test_cases_match_bench_step_keys():
 rows,data=load(); assert [r["case"] for r in rows]==list(data["bench_step"])==["PD_payload0.0","PD_payload0.05","PID_payload0.0","PID_payload0.05"]
def test_json_only_keys_divergence():
 rows,data=load(); jk=set(next(iter(data["bench_step"].values()))); assert jk-set(rows[0])=={"ki","payload_kg"}; assert set(rows[0])-jk=={"case"}
def test_top_level_and_gains():
 _,data=load(); assert list(data)==["gains","bench_step","ki_sweep_payload","gazebo"]; assert data["gains"]=={"kp":8.0,"kd":0.55,"ki_pid":1.2,"ki_pd":0.0,"cap_nm":1.4}; assert data["gazebo"]=={}
def test_values_agree_4dp():
 rows,data=load()
 for r in rows:
  j=data["bench_step"][r["case"]]
  for k in list(r)[1:]: assert abs(float(r[k])-j[k])<=5e-5,(r["case"],k)
