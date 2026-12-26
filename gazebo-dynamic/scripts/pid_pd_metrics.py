#!/usr/bin/env python3
"""PID vs PD same-scenario metrics for the Delta joint controller (#84).

Two modes, never mixed:

1. Analytic (default): a single-joint step response simulated in pure
   Python with the exact gains/limits compiled into
   ``plugin/DeltaControl.cc`` (kp=8.0, kd=0.55, ki=1.2, torque cap
   1.40 N*m, integral clamp +/-0.03, conditional-integration
   anti-windup). PD is the identical controller with ki=0. The plant
   is a documented approximation (plugin inertia estimate + viscous
   damping + constant disturbance torque standing in for the gravity
   residual the feedforward does not cancel). These numbers are
   ANALYTIC, not Gazebo-measured; they compare the two controllers
   against each other, nothing more.

2. Log mode (--pid-log/--pd-log): the same metric maths applied to
   real ``control_log*.csv`` files from two Gazebo runs of the same
   scenario/seed (one with ki=1.2, one rebuilt with ki=0). This is
   the measured path Dash runs in the Gazebo environment:

       # PID run (current plugin), seed 7:
       ./run.sh   # -> results/control_log.csv ; save as pid_seed7.csv
       # PD run: set ki 1.2 -> 0.0 in plugin/DeltaControl.cc, rebuild,
       # rerun the identical seed/scenario, save as pd_seed7.csv
       python3 scripts/pid_pd_metrics.py --pid-log pid_seed7.csv \
           --pd-log pd_seed7.csv --out-dir results/pid_pd_seed7

Metrics (both modes): tracking error RMS / mean-abs / max-abs (rad),
settling time to a 2%-of-step band (analytic step only; n/a for
trajectory logs), overshoot % (analytic step only), torque RMS /
peak / integral-of-abs (N*m, N*m*s), saturation % of samples at the
1.40 N*m cap. Plots are dependency-free SVG.

Tooling only: no controller default changes, so seed 7/42 behaviour
cannot change.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys

# Gains/limits exactly as compiled in plugin/DeltaControl.cc.
KP, KD, KI = 8.0, 0.55, 1.2
TORQUE_CAP_NM = 1.40
INTEGRAL_CLAMP = 0.03
# Plugin inertia estimate, no cube: 0.0008 + 0.112*0.06495^2 +
# (2*0.019 + 0.055/3) * 0.1299^2  ~= 0.00222 kg*m^2.
INERTIA = 0.0008 + 0.112 * 0.06495 ** 2 + (2 * 0.019 + 0.055 / 3.0) * 0.1299 ** 2
DAMPING = 0.02  # viscous damping, N*m*s/rad (analytic assumption)


def simulate(ki, step=0.2, disturbance=0.10, duration=3.0, dt=0.001,
             kp=KP, kd=KD, cap=TORQUE_CAP_NM):
    """Step response of one joint; returns dict of time series.

    Plant: INERTIA*qdd + DAMPING*qd = tau - disturbance.
    Controller mirrors the plugin: tau = clamp(kp*e + kd*(0-qd)
    + ki*integral), conditional integration, integral clamp.
    Backlash/deadband/feedforward are omitted (documented analytic
    simplification; feedforward would only shrink the disturbance).
    """
    if dt <= 0 or duration <= 0:
        raise ValueError("dt and duration must be positive")
    n = int(round(duration / dt))
    t, q, qd, tau, err = [], [], [], [], []
    integral = 0.0
    qv = qdv = 0.0
    for i in range(n + 1):
        e = step - qv
        u = kp * e + kd * (0.0 - qdv) + ki * integral
        tv = max(-cap, min(cap, u))
        if not (tv != u and e * u > 0):
            integral = max(-INTEGRAL_CLAMP,
                           min(INTEGRAL_CLAMP, integral + e * dt))
        t.append(i * dt); q.append(qv); qd.append(qdv)
        tau.append(tv); err.append(e)
        qdd = (tv - disturbance - DAMPING * qdv) / INERTIA
        qdv += qdd * dt
        qv += qdv * dt
    return {"t": t, "q": q, "qd": qd, "tau": tau, "err": err,
            "qdes": [step] * len(t)}


def _rms(xs):
    return math.sqrt(sum(x * x for x in xs) / len(xs)) if xs else None


def metrics(series, step=None, cap=TORQUE_CAP_NM):
    """Metric dict from t/err/tau (+q/qdes for step metrics)."""
    t, err, tau = series["t"], series["err"], series["tau"]
    if not t or len(t) != len(err) or len(t) != len(tau):
        raise ValueError("series must be non-empty and equal length")
    # Log mode flattens 3 joints per timestamp, so (span)/(samples-1)
    # would understate dt ~3x; read_log supplies the true row dt and a
    # per-joint trapezoidal torque integral. Analytic series: plain dt.
    dt = series.get("dt_s") or ((t[-1] - t[0]) / (len(t) - 1)
                                if len(t) > 1 else 0.0)
    m = {
        "samples": len(t),
        "error_rms_rad": _rms(err),
        "error_mean_abs_rad": sum(abs(e) for e in err) / len(err),
        "error_max_abs_rad": max(abs(e) for e in err),
        "error_final_rad": err[-1],
        "torque_rms_nm": _rms(tau),
        "torque_peak_nm": max(abs(x) for x in tau),
        "torque_integral_abs_nm_s": series.get(
            "torque_integral_abs_nm_s",
            dt * (sum(abs(x) for x in tau)
                  - 0.5 * (abs(tau[0]) + abs(tau[-1])))),  # trapezoidal
        "saturation_percent": 100.0 * sum(
            1 for x in tau if abs(x) >= cap - 1e-12) / len(tau),
        "settling_time_s": None,
        "overshoot_percent": None,
    }
    if step:
        band = 0.02 * abs(step)
        last_out = None
        for i, e in enumerate(err):
            if abs(e) > band:
                last_out = i
        m["settling_time_s"] = (t[last_out + 1]
                                if last_out is not None
                                and last_out + 1 < len(t) else
                                (t[0] if last_out is None else None))
        q = series.get("q")
        if q:
            over = (max(q) - step) if step > 0 else (step - min(q))
            m["overshoot_percent"] = max(0.0, 100.0 * over / abs(step))
    return m


def read_log(path):
    """control_log CSV -> aggregated err/tau series over all joints.

    Needs t, q0..2, qdes0..2, tau0..2 (current plugin log format).
    Raises ValueError with the missing columns named, never guesses.
    """
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise ValueError(f"{path}: no rows")
    need = ["t"] + [f"{p}{i}" for p in ("q", "qdes", "tau")
                    for i in range(3)]
    missing = [c for c in need if c not in rows[0]]
    if missing:
        raise ValueError(f"{path}: missing columns {missing} "
                         "(old-format log without qdes cannot give "
                         "tracking error)")
    t, err, tau = [], [], []
    row_t, tau_by_joint = [], [[], [], []]
    for r in rows:
        try:
            tv = float(r["t"])
            es = [float(r[f"qdes{i}"]) - float(r[f"q{i}"]) for i in range(3)]
            ts = [float(r[f"tau{i}"]) for i in range(3)]
        except (TypeError, ValueError):
            continue
        if not all(math.isfinite(x) for x in [tv] + es + ts):
            continue
        row_t.append(tv)
        for j, (e, x) in enumerate(zip(es, ts)):
            t.append(tv); err.append(e); tau.append(x)
            tau_by_joint[j].append(x)
    if not t:
        raise ValueError(f"{path}: no finite numeric rows")
    # True row dt (median step) + per-joint trapezoidal |tau| integral,
    # summed over joints. Flattened t repeats each timestamp 3x; using
    # it for dt understated the integral ~3x (A2 review 2026-12-26).
    diffs = sorted(b - a for a, b in zip(row_t, row_t[1:]) if b > a)
    dt_s = diffs[len(diffs) // 2] if diffs else 0.0
    integral = 0.0
    for joint_tau in tau_by_joint:
        for i in range(1, len(row_t)):
            integral += 0.5 * (abs(joint_tau[i]) + abs(joint_tau[i - 1])) \
                * (row_t[i] - row_t[i - 1])
    return {"t": t, "err": err, "tau": tau, "dt_s": dt_s,
            "rows": len(row_t),
            "torque_integral_abs_nm_s": integral}


def _svg_plot(path, title, series, ylabel):
    """series: list of (label, xs, ys, colour). Pure-stdlib SVG."""
    w, h, pad = 720, 360, 48
    xs = [x for _, a, _, _ in series for x in a]
    ys = [y for _, _, b, _ in series for y in b]
    x0, x1 = min(xs), max(xs)
    y0, y1 = min(ys), max(ys)
    if x1 == x0:
        x1 = x0 + 1
    if y1 == y0:
        y1 = y0 + 1
    ypad = 0.05 * (y1 - y0); y0 -= ypad; y1 += ypad

    def px(x):
        return pad + (x - x0) / (x1 - x0) * (w - 2 * pad)

    def py(y):
        return h - pad - (y - y0) / (y1 - y0) * (h - 2 * pad)

    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" '
           f'height="{h}" font-family="sans-serif" font-size="12">',
           f'<rect width="{w}" height="{h}" fill="white"/>',
           f'<text x="{w/2}" y="20" text-anchor="middle" '
           f'font-size="14">{title}</text>',
           f'<line x1="{pad}" y1="{py(0) if y0 < 0 < y1 else h-pad}" '
           f'x2="{w-pad}" y2="{py(0) if y0 < 0 < y1 else h-pad}" '
           'stroke="#ccc"/>',
           f'<text x="8" y="{h/2}" transform="rotate(-90 8 {h/2})" '
           f'text-anchor="middle">{ylabel}</text>',
           f'<text x="{w/2}" y="{h-8}" text-anchor="middle">t (s)</text>']
    for i, (label, a, b, colour) in enumerate(series):
        pts = " ".join(f"{px(x):.1f},{py(y):.1f}" for x, y in zip(a, b))
        out.append(f'<polyline fill="none" stroke="{colour}" '
                   f'stroke-width="1.5" points="{pts}"/>')
        out.append(f'<text x="{pad+8}" y="{36+i*16}" '
                   f'fill="{colour}">{label}</text>')
    out.append("</svg>")
    with open(path, "w") as fh:
        fh.write("\n".join(out) + "\n")


def _fmt(v):
    return "n/a" if v is None else f"{v:.5g}"


def render_markdown(pid, pd, mode_note):
    keys = [("error_rms_rad", "error RMS (rad)"),
            ("error_mean_abs_rad", "error mean |e| (rad)"),
            ("error_max_abs_rad", "error max |e| (rad)"),
            ("error_final_rad", "final error (rad)"),
            ("settling_time_s", "settling time 2% (s)"),
            ("overshoot_percent", "overshoot (%)"),
            ("torque_rms_nm", "torque RMS (N*m)"),
            ("torque_peak_nm", "torque peak (N*m)"),
            ("torque_integral_abs_nm_s", "integral |tau| (N*m*s)"),
            ("saturation_percent", "saturation (% samples)")]
    lines = [f"PID vs PD — {mode_note}", "",
             "| metric | PID (ki=1.2) | PD (ki=0) |", "|---|---|---|"]
    for k, label in keys:
        lines.append(f"| {label} | {_fmt(pid[k])} | {_fmt(pd[k])} |")
    return "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--pid-log")
    ap.add_argument("--pd-log")
    ap.add_argument("--step", type=float, default=0.2)
    ap.add_argument("--disturbance", type=float, default=0.10,
                    help="constant disturbance torque N*m (analytic)")
    ap.add_argument("--duration", type=float, default=3.0)
    ap.add_argument("--out-dir", default="results/pid_pd")
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args(argv)
    if bool(args.pid_log) != bool(args.pd_log):
        ap.error("--pid-log and --pd-log must be given together")
    os.makedirs(args.out_dir, exist_ok=True)
    if args.pid_log:
        pid_s, pd_s = read_log(args.pid_log), read_log(args.pd_log)
        pid_m, pd_m = metrics(pid_s), metrics(pd_s)
        note = (f"measured logs {args.pid_log} vs {args.pd_log} "
                "(same scenario/seed required; settling/overshoot "
                "n/a for trajectory logs)")
        _svg_plot(os.path.join(args.out_dir, "error.svg"),
                  "Tracking error (log)", [
                      ("PID", pid_s["t"], pid_s["err"], "#c00"),
                      ("PD", pd_s["t"], pd_s["err"], "#06c")], "err (rad)")
        _svg_plot(os.path.join(args.out_dir, "torque.svg"),
                  "Torque (log)", [
                      ("PID", pid_s["t"], pid_s["tau"], "#c00"),
                      ("PD", pd_s["t"], pd_s["tau"], "#06c")], "tau (N*m)")
    else:
        pid_s = simulate(KI, args.step, args.disturbance, args.duration)
        pd_s = simulate(0.0, args.step, args.disturbance, args.duration)
        pid_m = metrics(pid_s, step=args.step)
        pd_m = metrics(pd_s, step=args.step)
        note = (f"ANALYTIC step {args.step} rad, disturbance "
                f"{args.disturbance} N*m, kp={KP} kd={KD} cap="
                f"{TORQUE_CAP_NM} — not Gazebo-measured")
        _svg_plot(os.path.join(args.out_dir, "response.svg"),
                  "Joint step response (analytic)", [
                      ("qdes", pid_s["t"], pid_s["qdes"], "#999"),
                      ("PID q", pid_s["t"], pid_s["q"], "#c00"),
                      ("PD q", pd_s["t"], pd_s["q"], "#06c")], "q (rad)")
        _svg_plot(os.path.join(args.out_dir, "error.svg"),
                  "Tracking error (analytic)", [
                      ("PID", pid_s["t"], pid_s["err"], "#c00"),
                      ("PD", pd_s["t"], pd_s["err"], "#06c")], "err (rad)")
        _svg_plot(os.path.join(args.out_dir, "torque.svg"),
                  "Torque (analytic)", [
                      ("PID", pid_s["t"], pid_s["tau"], "#c00"),
                      ("PD", pd_s["t"], pd_s["tau"], "#06c")], "tau (N*m)")
    md = render_markdown(pid_m, pd_m, note)
    with open(os.path.join(args.out_dir, "pid_vs_pd.md"), "w") as fh:
        fh.write(md)
    with open(os.path.join(args.out_dir, "pid_vs_pd.json"), "w") as fh:
        json.dump({"note": note, "pid": pid_m, "pd": pd_m}, fh, indent=2)
    print(json.dumps({"pid": pid_m, "pd": pd_m}, indent=2)
          if args.json else md)
    return 0


if __name__ == "__main__":
    sys.exit(main())
