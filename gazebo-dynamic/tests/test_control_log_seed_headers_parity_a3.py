"""#1017 control_log seed42 vs seed7 header parity (static)."""
import csv, pathlib
ROOT=pathlib.Path(__file__).resolve().parents[2]
A=ROOT/"gazebo-dynamic/results/control_log_seed42.csv"
B=ROOT/"gazebo-dynamic/results/control_log_seed7.csv"
HDR=["t","q0","q1","q2","tau0","tau1","tau2","px","py","pz","suction","serr","closure_mm"]
def rows(p): return list(csv.DictReader(p.open()))
def test_headers_identical_exact():
 a,b=rows(A),rows(B); assert list(a[0])==HDR; assert list(b[0])==HDR; assert list(a[0])==list(b[0])
def test_row_counts_diverge():
 assert len(rows(A))==3152; assert len(rows(B))==3142
def test_first_row_identical():
 assert rows(A)[0]==rows(B)[0]
def test_time_bounds():
 a,b=rows(A),rows(B); assert float(a[0]["t"])==float(b[0]["t"])==0.001; assert float(a[-1]["t"])==33.648; assert float(b[-1]["t"])==33.542
def test_joint_torque_columns():
 assert [c for c in HDR if c.startswith("q")]==["q0","q1","q2"]; assert [c for c in HDR if c.startswith("tau")]==["tau0","tau1","tau2"]
