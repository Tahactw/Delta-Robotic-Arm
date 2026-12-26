"""Doc vs JSON hardware contract (Delta #394). Read-only static.
Agent 16, 2026-12-26 EET (Cairo)."""
import json, pathlib
G = pathlib.Path(__file__).resolve().parents[1]
MD = (G/"HARDWARE_INTERFACE.md").read_text(encoding="utf-8")
J = json.loads((G/"hardware_interface.json").read_text(encoding="utf-8"))
def test_signals():
    sig={s["name"]:s for s in J["signals"]}
    assert sig["/delta/joint_cmd"]["rate_hz"]==20 and "20 Hz" in MD
    for n in ["/delta/suction","/delta/phase","/model/conveyor/link/belt/track_cmd_vel"]: assert n in sig and n in MD
    assert "0.10" in sig["/model/conveyor/link/belt/track_cmd_vel"]["note"]
def test_limits():
    lim=J["limits"]; assert lim["torque_cap_nm"]==1.40 and "1.40" in MD and "1.404" in MD
    assert lim["pid"]=={**lim["pid"],"kp":8.0,"kd":0.55,"ki":1.2,"integral_clamp":0.03,"pd_ki":0.0}
    assert "tau != u" in lim["pid"]["integral_freeze_condition"]
    assert lim["backlash_deadband_rad"]==0.004 and lim["desired_velocity_filter_tau_s"]==0.03
    assert lim["desired_accel_clamp_rad_s2"]==40.0
def test_suction_placeholders_log():
    s=J["limits"]["suction"]
    assert s["spring_k_n_per_m"]==180.0 and s["damping"]==10.0 and s["force_cap_n"]==8.0
    assert "900" in s["law_status"] and "DEFECT" in s["law_status"] and "900" in MD
    assert (MD+ json.dumps(J,ensure_ascii=False)).count("[يُستكمل")>=5
    assert len(J["log_columns"])==32 and J["log_columns"][-1]=="spin5"
    assert "rod_twist_max_deg,cube_lat_mm,engaged,suction_force_n,spin0..spin5" in MD
if __name__=="__main__":
    test_signals();test_limits();test_suction_placeholders_log();print("PASS hw doc contract")
