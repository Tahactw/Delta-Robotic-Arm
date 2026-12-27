"""#1085 torque_report.py thresholds vs PID.md torque anchors (static)."""
import ast, pathlib, re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/torque_report.py").read_text()
PID=(ROOT/"gazebo-dynamic/PID.md").read_text()
CONST={n.targets[0].id:ast.literal_eval(n.value) for n in ast.parse(SRC).body
       if isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name)
       and isinstance(n.value,ast.Constant)}
def test_cap_anchor_parity():
    assert CONST["DEFAULT_CAP"]==1.40
    assert "hard cap 1.40 N·m" in PID and PID.count("1.40")==5
    assert "--cap 1.40" in SRC and "default=DEFAULT_CAP" in SRC
def test_peak_and_sat_table_anchors():
    rows=[l for l in PID.splitlines() if re.match(r"\| (PD|PID),",l)]
    assert len(rows)==4
    assert all("| 1.40 |" in r and r.rstrip().endswith("| 0.03 |") for r in rows)
    assert "peak = cap for 1 ms" in PID
def test_near_cap_threshold_no_pid_anchor_divergence():
    assert CONST["NEAR_CAP_FRACTION"]==0.90
    assert "near_threshold = NEAR_CAP_FRACTION * cap" in SRC
    assert abs(CONST["NEAR_CAP_FRACTION"]*CONST["DEFAULT_CAP"]-1.26)<1e-12
    assert "0.90" not in PID and "near-cap" not in PID and "1.26" not in PID
def test_saturation_counting_rule_epsilon():
    assert SRC.count("cap * (1.0 - 1e-9)")==2 and "cap * (1.0 + 1e-9)" in SRC
    assert '"saturation_rule": "|tau| >= cap * (1 - 1e-9), as metrics_report.py"' in SRC
    assert "1e-9" not in PID  # counting rule is script-only, PID.md states sat % only
def test_clamp_authority_anchor_not_in_report():
    assert "integral clamp ±0.03" in PID and "0.036 N·m" in PID
    assert abs(1.2*0.03-0.036)<1e-12  # ki x clamp = stated authority
    assert "0.036" not in SRC and "clamp" in SRC  # clamp mentioned only as cap origin
    assert "kp=8, kd=0.55, ki=1.2" in PID and "ki=0" in PID
