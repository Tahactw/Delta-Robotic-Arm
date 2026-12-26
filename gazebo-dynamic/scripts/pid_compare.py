"""PID vs PD comparison (PID-A, issue #73).

Two layers, same gains everywhere (kp=8, kd=0.55; PID ki=1.2, PD ki=0;
cap 1.40 N*m, integral clamp/conditional integration as in plugin):

1. Deterministic single-joint step bench (this script, no Gazebo):
   plant inertia/gravity from control.FeedforwardParams, joint damping
   0.02 + friction 0.011 (gen_world motor axis), feedforward computed
   for the no-payload model. With payload (50 g cube) the plant gravity
   grows but ff does not -- the exact model-mismatch the integral term
   exists to absorb. Step 0.24 -> 0.44 rad, 3 s, dt=1 ms.
   Metrics: overshoot, 2% settling time, steady-state error, RMS
   error, peak/RMS torque, saturation fraction. A ki sweep documents
   the tuning choice.
2. Gazebo control_log.csv parsing (--log LABEL=path): per-run and
   suction on/off (payload / no payload) tracking error, torque,
   saturation, closure. Seed-gate verified counts come from
   run_result.json, parsed by the caller, never invented here.

Outputs: results/pid_compare.json, results/pid_compare.csv,
results/pid_compare.png (step response + torque, payload panels).
"""
import argparse, csv, json, math, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from control import TorqueController, FeedforwardParams, TORQUE_CAP_NM

KP, KD, KI_PID = 8.0, 0.55, 1.2
DAMPING, FRICTION = 0.02, 0.011      # gen_world motor axis dynamics
Q_START, Q_STEP, T_END, DT = 0.24, 0.20, 3.0, 0.001
INTEGRAL_CLAMP = 0.03                # plugin integ_ clamp


def plant_coeffs(payload_kg):
    p = FeedforwardParams(payload_mass=payload_kg)
    tip = 2 * p.rod_mass + (p.effector_mass + p.payload_mass) / 3.0
    inertia = (p.upper_arm_inertia + p.upper_arm_mass * p.upper_arm_com ** 2
               + tip * p.l_upper ** 2)
    grav = p.gravity * (p.upper_arm_mass * p.upper_arm_com
                        + tip * p.l_upper)
    return inertia, grav


def run_step(ki, payload_kg):
    """Step response; ff uses no-payload gravity (model mismatch)."""
    inertia, grav_actual = plant_coeffs(payload_kg)
    _, grav_ff = plant_coeffs(0.0)
    ctl = TorqueController(KP, KD, ki=ki, cap=TORQUE_CAP_NM)
    q, qd, qdes = Q_START, 0.0, Q_START + Q_STEP
    rows = []
    for k in range(int(T_END / DT) + 1):
        t = k * DT
        err = qdes - q
        ff = -grav_ff * math.cos(q)
        tau = ctl.step(err, -qd, ff, DT)
        ctl.integral = max(-INTEGRAL_CLAMP,
                           min(INTEGRAL_CLAMP, ctl.integral))
        rows.append((t, q, err, tau))
        qdd = (tau - DAMPING * qd - FRICTION * math.tanh(qd / 0.01)
               + grav_actual * math.cos(q)) / inertia  # gravity assists +q
        qd += qdd * DT
        q += qd * DT
    band = 0.02 * Q_STEP
    settling = max((t for t, qq, e, _ in rows if abs(e) > band),
                   default=0.0)
    ss = [e for t, qq, e, _ in rows if t >= T_END - 0.5]
    return {
        "ki": ki, "payload_kg": payload_kg,
        "overshoot_pct": max(0.0, (max(qq for _, qq, _, _ in rows)
                                   - qdes) / Q_STEP * 100),
        "settling_s": settling,
        "ss_error_mrad": sum(ss) / len(ss) * 1000,
        "rms_error_mrad": math.sqrt(
            sum(e * e for _, _, e, _ in rows) / len(rows)) * 1000,
        "peak_torque_nm": max(abs(tau) for _, _, _, tau in rows),
        "rms_torque_nm": math.sqrt(
            sum(tau * tau for _, _, _, tau in rows) / len(rows)),
        "saturation_pct": ctl.saturation_fraction * 100,
    }, rows


def parse_gazebo_log(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    def stats(sel):
        r = [x for x in rows if sel(x)]
        if not r:
            return {"samples": 0}
        track = [float(x["track_err_rad"]) for x in r]
        taus = [abs(float(x[f"tau{i}"])) for x in r for i in range(3)]
        return {
            "samples": len(r),
            "track_err_mean_mrad": sum(track) / len(track) * 1000,
            "track_err_max_mrad": max(track) * 1000,
            "torque_peak_nm": max(taus),
            "torque_rms_nm": math.sqrt(sum(t * t for t in taus) / len(taus)),
            "saturation_pct": 100 * sum(
                int(float(x["saturated"])) for x in r) / len(r),
            "closure_mean_mm": sum(float(x["closure_mm"]) for x in r) / len(r),
            "closure_max_mm": max(float(x["closure_mm"]) for x in r),
        }
    return {"all": stats(lambda x: True),
            "no_payload": stats(lambda x: float(x["suction"]) == 0),
            "payload": stats(lambda x: float(x["suction"]) == 1)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--log", action="append", default=[],
                    help="LABEL=path/to/control_log.csv (repeatable)")
    ap.add_argument("--out-dir", default="results")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    bench, series = {}, {}
    for name, ki in (("PD", 0.0), ("PID", KI_PID)):
        for payload in (0.0, 0.05):
            key = f"{name}_payload{payload}"
            bench[key], series[key] = run_step(ki, payload)
    sweep = [run_step(ki, 0.05)[0]
             for ki in (0.0, 0.3, 0.6, 1.2, 2.4, 4.8)]
    gazebo = {}
    for item in args.log:
        label, path = item.split("=", 1)
        gazebo[label] = parse_gazebo_log(path)

    out = {"gains": {"kp": KP, "kd": KD, "ki_pid": KI_PID, "ki_pd": 0.0,
                     "cap_nm": TORQUE_CAP_NM},
           "bench_step": bench, "ki_sweep_payload": sweep,
           "gazebo": gazebo}
    with open(os.path.join(args.out_dir, "pid_compare.json"), "w") as f:
        json.dump(out, f, indent=2)
    with open(os.path.join(args.out_dir, "pid_compare.csv"), "w",
              newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "overshoot_pct", "settling_s", "ss_error_mrad",
                    "rms_error_mrad", "peak_torque_nm", "rms_torque_nm",
                    "saturation_pct"])
        for k, m in bench.items():
            w.writerow([k] + [f"{m[c]:.4f}" for c in
                              ("overshoot_pct", "settling_s", "ss_error_mrad",
                               "rms_error_mrad", "peak_torque_nm",
                               "rms_torque_nm", "saturation_pct")])

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharex=True)
    for col, payload in enumerate((0.0, 0.05)):
        for name in ("PD", "PID"):
            rows = series[f"{name}_payload{payload}"]
            axes[0][col].plot([r[0] for r in rows], [r[1] for r in rows],
                              label=name)
            axes[1][col].plot([r[0] for r in rows], [r[3] for r in rows],
                              label=name)
        axes[0][col].axhline(Q_START + Q_STEP, ls="--", c="grey", lw=0.8)
        axes[0][col].set_title(f"payload {payload} kg — joint angle (rad)")
        axes[1][col].set_title("torque (N·m)")
        axes[1][col].set_xlabel("t (s)")
        for ax in (axes[0][col], axes[1][col]):
            ax.legend(); ax.grid(alpha=0.3)
    fig.suptitle("Delta joint step 0.24→0.44 rad: PD (ki=0) vs "
                 "PID (ki=1.2), kp=8 kd=0.55")
    fig.tight_layout()
    fig.savefig(os.path.join(args.out_dir, "pid_compare.png"), dpi=130)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
