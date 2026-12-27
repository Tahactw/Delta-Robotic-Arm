"""#1084 pid_vs_pd.md stated metrics vs pid_vs_pd.json values (static, analytic layer)."""
import json, pathlib, re
ROOT=pathlib.Path(__file__).resolve().parents[2]
MD=(ROOT/"gazebo-dynamic/results/pid_pd/pid_vs_pd.md").read_text()
J=json.loads((ROOT/"gazebo-dynamic/results/pid_pd/pid_vs_pd.json").read_text())
ROWS={}
for line in MD.splitlines():
    if line.startswith("|") and "metric" not in line and "---" not in line:
        c=[x.strip() for x in line.strip().strip("|").split("|")]; ROWS["|".join(c[:-2]).replace("mean|e|(","mean |e| (").replace("max|e|(","max |e| (").replace("integral|tau|(","integral |tau| (").strip()]=(c[-2],c[-1])
MAP={"error RMS (rad)":"error_rms_rad","error mean |e| (rad)":"error_mean_abs_rad",
"error max |e| (rad)":"error_max_abs_rad","final error (rad)":"error_final_rad",
"overshoot (%)":"overshoot_percent","torque RMS (N*m)":"torque_rms_nm",
"torque peak (N*m)":"torque_peak_nm","integral |tau| (N*m*s)":"torque_integral_abs_nm_s",
"saturation (% samples)":"saturation_percent"}
def test_title_note_and_gains_exact():
    assert MD.splitlines()[0]=="PID vs PD — "+J["note"]
    assert "ANALYTIC" in J["note"] and "not Gazebo-measured" in J["note"]
    assert "| metric | PID (ki=1.2) | PD (ki=0) |" in MD
    assert "kp=8.0 kd=0.55 cap=1.4" in MD and "step 0.2 rad" in MD and "disturbance 0.1" in MD
def test_row_set_exact():
    assert list(ROWS)==list(MAP)+["settling time 2% (s)"] or set(ROWS)==set(MAP)|{"settling time 2% (s)"}
    assert len(ROWS)==10
def test_values_are_json_rounded_to_displayed_decimals():
    for label,key in MAP.items():
        for col,side in enumerate(("pid","pd")):
            shown=ROWS[label][col]; dec=len(shown.split(".")[1]) if "." in shown else 0
            assert abs(float(shown)-round(J[side][key],dec))<1e-12,(label,side,shown,J[side][key])
def test_settling_null_vs_na_and_overshoot_zero():
    assert ROWS["settling time 2% (s)"]==("n/a","n/a")
    assert J["pid"]["settling_time_s"] is None and J["pd"]["settling_time_s"] is None
    assert ROWS["overshoot (%)"]==("0","0")==tuple(str(int(J[s]["overshoot_percent"])) for s in ("pid","pd"))
def test_json_only_samples_and_ordering_divergence():
    assert J["pid"]["samples"]==J["pd"]["samples"]==3001 and "3001" not in MD and "samples" not in MD.split("saturation")[0]
    assert J["pid"]["error_rms_rad"]<J["pd"]["error_rms_rad"]
    assert J["pid"]["error_final_rad"]==0.008 or abs(J["pid"]["error_final_rad"]-0.008)<1e-9
    assert abs(J["pd"]["error_final_rad"]-0.0125)<1e-9
    assert set(J)=={"note","pid","pd"} and set(J["pid"])==set(J["pd"])
