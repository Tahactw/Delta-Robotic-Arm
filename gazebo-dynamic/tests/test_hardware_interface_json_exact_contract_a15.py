"""Static exact-pin contract gazebo-dynamic/hardware_interface.json (#648)."""
import hashlib, json, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "hardware_interface.json"
EXPECTED_SIZE = 4321
EXPECTED_SHA256 = "0a28699cc0e22e1d16ec8856ee412b635e6d2099c0e2d9da0084a903e81cad45"
HEADINGS = ['{', '  "contract": "delta-hardware-interface",', '  "version": 1,', '  "source_of_truth": "current gazebo-dynamic code on main (plugin/DeltaControl.cc, scripts/main.py, scripts/control.py)",', '  "signals": [', '    {"name": "/delta/joint_cmd", "direction": "control_to_hardware", "type": "Vector3d (q0,q1,q2)", "unit": "rad", "rate_hz": 20, "note": "desired joint angles, published per 50 ms chunk; q=0 upper arm horizontal per kinematics convention"},', '    {"name": "/delta/suction", "direction": "control_to_hardware", "type": "StringMsg", "unit": "cube name or empty=release", "rate_hz": null, "note": "sim addressing only; real hardware needs a boolean/valve signal [يُستكمل: نوع مشغّل الشفط الحقيقي]"},', '    {"name": "/delta/phase", "direction": "control_to_hardware", "type": "StringMsg", "unit": "phase label", "rate_hz": null, "note": "logging/diagnostics only, not a safety signal"},', '    {"name": "/model/conveyor/link/belt/track_cmd_vel", "direction": "control_to_hardware", "type": "Double", "unit": "m/s", "rate_hz": null, "note": "belt speed command, validated default 0.10 m/s"},', '    {"name": "joint_position_feedback", "direction": "hardware_to_control", "type": "3x double (q0,q1,q2)", "unit": "rad", "rate_hz": null, "note": "sim: JointPosition component; real encoder type/resolution [يُستكمل: نوع الإنكودر ودقته]"},', '    {"name": "joint_velocity_feedback", "direction": "hardware_to_control", "type": "3x double", "unit": "rad/s", "rate_hz": null, "note": "sim: JointVelocity component; real source [يُستكمل: مصدر قياس السرعة]"},', '    {"name": "joint_torque_cmd", "direction": "control_to_hardware", "type": "3x double (tau0,tau1,tau2)", "unit": "N·m", "rate_hz": null, "note": "sim: JointForceCmd per motor joint; real drive interface [يُستكمل: واجهة الدرايفر/المحرك]"}', '  ],', '  "limits": {', '    "torque_cap_nm": 1.40,', '    "torque_cap_derivation": "0.52 N·m holding x 3:1 x eta 0.90 = 1.404 ≈ 1.40 (plugin comment)",', '    "pid": {"kp": 8.0, "kd": 0.55, "ki": 1.2, "integral_clamp": 0.03, "pd_ki": 0.0,', '      "integral_freeze_condition": "freeze iff tau != u and err*u > 0 (torque saturated in error direction); otherwise integ = clamp(integ + err*dt, -0.03, +0.03)"},', '    "backlash_deadband_rad": 0.004,', '    "desired_velocity_filter_tau_s": 0.03,', '    "desired_accel_clamp_rad_s2": 40.0,', '    "suction": {"engage_serr_m": 0.028, "force_cap_n": 8.0, "spring_k_n_per_m": 180.0, "damping": 10.0, "cube_mass_kg": 0.05, "cube_half_size_m": 0.020, "law": "documented/target: F = m*g + 180*err + 10*(v_cup - v_cube) relative damping", "law_status": "DEFECT #120/#124: merged plugin lateral k900/c30; Remy DECISION suction-law r1 Option A align plugin to 180/10 (Dash/Agent 4); alignment PR + physical gate (compile, seed 7/42) owed; do not use 900/30 for hardware"},', '    "joint_angle_limits_rad": "[يُستكمل: حدود زوايا المفاصل الميكانيكية غير موثقة في الكود الحالي]",', '    "joint_velocity_limit_rad_s": "[يُستكمل: حد سرعة المفصل الحقيقي؛ 8 rad/s في control.py نموذج واقعية مشغّل اختياري لا حد موثق]"', '  },', '  "safety": [', '    "non-finite q0/scenario params rejected, validated defaults kept (plugin)",', '    "hard torque saturation at ±1.40 N·m, conditional-integration anti-windup",', '    "suction force capped 8 N, tilt torque capped 0.06 N·m, non-finite force zeroed",', '    "emergency stop / watchdog / command timeout: [يُستكمل: غير موجودة في الكود الحالي، مطلوبة قبل أي هاردوير حقيقي]",', '    "power, wiring, driver, motor model beyond 0.52 N·m holding + 3:1: [يُستكمل: غير موثقة]"', '  ],', '  "log_columns": ["t", "q0", "q1", "q2", "tau0", "tau1", "tau2", "px", "py", "pz", "suction", "serr", "closure_mm", "phase", "qdes0", "qdes1", "qdes2", "track_err_rad", "saturated", "ff0", "ff1", "ff2", "rod_twist_max_deg", "cube_lat_mm", "engaged", "suction_force_n", "spin0", "spin1", "spin2", "spin3", "spin4", "spin5"],', '  "sim_real_boundary": "ROS2/hardware layer must preserve: joint_cmd rad @20Hz, torque cap 1.40, PID gains, suction engage semantics; replace cube-name suction addressing and ground-truth feedback with real sensors before hardware use."', '}']

TOP_KEYS = ['contract', 'version', 'source_of_truth', 'signals', 'limits', 'safety', 'log_columns', 'sim_real_boundary']
SIGNAL_NAMES = ['/delta/joint_cmd', '/delta/suction', '/delta/phase', '/model/conveyor/link/belt/track_cmd_vel', 'joint_position_feedback', 'joint_velocity_feedback', 'joint_torque_cmd']
LIMITS_KEYS = ['torque_cap_nm', 'torque_cap_derivation', 'pid', 'backlash_deadband_rad', 'desired_velocity_filter_tau_s', 'desired_accel_clamp_rad_s2', 'suction', 'joint_angle_limits_rad', 'joint_velocity_limit_rad_s']
PID_KEYS = ['kp', 'kd', 'ki', 'integral_clamp', 'pd_ki', 'integral_freeze_condition']
SUCTION_KEYS = ['engage_serr_m', 'force_cap_n', 'spring_k_n_per_m', 'damping', 'cube_mass_kg', 'cube_half_size_m', 'law', 'law_status']
LOG_COLUMNS = ['t', 'q0', 'q1', 'q2', 'tau0', 'tau1', 'tau2', 'px', 'py', 'pz', 'suction', 'serr', 'closure_mm', 'phase', 'qdes0', 'qdes1', 'qdes2', 'track_err_rad', 'saturated', 'ff0', 'ff1', 'ff2', 'rod_twist_max_deg', 'cube_lat_mm', 'engaged', 'suction_force_n', 'spin0', 'spin1', 'spin2', 'spin3', 'spin4', 'spin5']
def errors(text):
    errs=[]
    raw=text.encode()
    if len(raw)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-source pin differs")
    if HEADINGS:
        heads=text.splitlines()
        if heads!=HEADINGS: errs.append(f"headings: {heads}")
    try: data=json.loads(text)
    except Exception: errs.append("invalid json"); return errs
    if list(data)!=TOP_KEYS: errs.append("top keys")
    if [x.get("name") for x in data.get("signals",[])]!=SIGNAL_NAMES: errs.append("signal names")
    lim=data.get("limits",{})
    if list(lim)!=LIMITS_KEYS: errs.append("limits keys")
    if list(lim.get("pid",{}))!=PID_KEYS: errs.append("pid keys")
    if list(lim.get("suction",{}))!=SUCTION_KEYS: errs.append("suction keys")
    if len(data.get("safety",[]))!=5: errs.append("safety count")
    if data.get("log_columns")!=LOG_COLUMNS: errs.append("log columns")
    return errs
class Exact(unittest.TestCase):
    def setUp(self): self.text=SRC.read_text()
    def test_contract(self): self.assertEqual(errors(self.text),[])
    def test_mutations_fail(self):
        for app in ["Verified canonical.\n","تم التحقق.\n","extra line\n"]:
            self.assertTrue(errors(self.text+app),app)
        lines=self.text.splitlines(keepends=True)
        self.assertTrue(errors("".join(lines[1:])))
        self.assertTrue(errors("".join(lines[1:]+lines[:1])))
        self.assertTrue(errors(self.text+lines[0]))
        # same-length rewording of first alphabetic char
        t=list(self.text)
        for i,c in enumerate(t):
            if c.isalpha(): t[i]="X" if c!="X" else "Y"; break
        self.assertTrue(errors("".join(t)))
if __name__=="__main__": unittest.main()
