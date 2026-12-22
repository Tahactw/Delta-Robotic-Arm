#!/usr/bin/env python3
"""Measure cube wobble during suction carry from wobble_log.json.

For each suction-on..off interval: identify the carried cube (nearest
cube top to the cup at switch-on), then over the carry phase
(on+0.7s .. off, i.e. after grip dwell + lift) compute:
  - tilt: angle between cube top-face normal and world +Z (deg)
  - position error vs cup target (effector xy, z-66mm), and its
    high-pass component (minus 0.25 s rolling mean) = oscillation
  - angular speed from quaternion differences
Usage: analyze_wobble.py [wobble_log.json] [label]
"""
import json, math, sys
import numpy as np

path = sys.argv[1] if len(sys.argv) > 1 else "wobble_log.json"
label = sys.argv[2] if len(sys.argv) > 2 else path
d = json.load(open(path))
poses, cmd, suc = d["pose_log"], np.array(d["cmd_log"]), d["suction_log"]

by_cube = {}
for row in poses:
    by_cube.setdefault(row[1], []).append(row)
for k in by_cube:
    by_cube[k] = np.array([r[0:1] + r[2:] for r in by_cube[k]], float)
    # cols: t x y z qx qy qz qw

def cmd_at(t):
    i = np.searchsorted(cmd[:, 0], t)
    i = min(max(i, 1), len(cmd) - 1)
    t0, t1 = cmd[i - 1, 0], cmd[i, 0]
    a = 0 if t1 == t0 else (t - t0) / (t1 - t0)
    return cmd[i - 1, 1:] * (1 - a) + cmd[i, 1:] * a

intervals, on = [], None
for t, is_on, color in suc:
    if is_on:
        on = (t, color)
    elif on:
        intervals.append((on[0], t, on[1])); on = None

print(f"== {label}: {len(intervals)} suction intervals")
agg = {"tilt_rms": [], "tilt_max": [], "err_rms_mm": [],
       "hp_rms_mm": [], "angvel_rms": []}
for t_on, t_off, color in intervals:
    cup = cmd_at(t_on) + np.array([0, 0, -0.050])
    best, bestd = None, 1e9
    for name, arr in by_cube.items():
        i = np.argmin(np.abs(arr[:, 0] - t_on))
        top = arr[i, 1:4] + np.array([0, 0, 0.016])
        dist = np.linalg.norm(top - cup)
        if dist < bestd:
            best, bestd = name, dist
    arr = by_cube[best]
    m = (arr[:, 0] >= t_on + 0.7) & (arr[:, 0] <= t_off)
    a = arr[m]
    if len(a) < 10:
        print(f"{best}: too few carry samples ({len(a)})"); continue
    q = a[:, 4:8]  # qx qy qz qw
    # top-face normal z-component: R[2,2] = 1-2(qx^2+qy^2)
    tilt = np.degrees(np.arccos(np.clip(1 - 2 * (q[:, 0]**2 + q[:, 1]**2), -1, 1)))
    target = np.array([cmd_at(t) + np.array([0, 0, -0.066]) for t in a[:, 0]])
    err = a[:, 1:4] - target
    # high-pass: subtract rolling mean (window ~0.25 s)
    dt = np.median(np.diff(a[:, 0]))
    w = max(3, int(round(0.25 / dt)) | 1)
    ker = np.ones(w) / w
    hp = err - np.stack([np.convolve(err[:, j], ker, mode="same")
                         for j in range(3)], axis=1)
    hp = hp[w:-w] if len(hp) > 2 * w else hp
    # angular speed from quaternion diffs
    dq = np.abs(np.sum(q[1:] * q[:-1], axis=1))
    ang = 2 * np.arccos(np.clip(dq, -1, 1)) / np.diff(a[:, 0])
    r = {
        "tilt_rms": float(np.sqrt(np.mean(tilt**2))),
        "tilt_max": float(tilt.max()),
        "err_rms_mm": float(np.sqrt(np.mean(np.sum(err**2, axis=1))) * 1000),
        "hp_rms_mm": float(np.sqrt(np.mean(np.sum(hp**2, axis=1))) * 1000),
        "angvel_rms": float(np.sqrt(np.mean(ang**2))),
    }
    for k, v in r.items():
        agg[k].append(v)
    print(f"{best:14s} carry {a[0,0]:.2f}-{a[-1,0]:.2f}s n={len(a)} "
          f"tilt RMS {r['tilt_rms']:.2f}deg max {r['tilt_max']:.2f}deg | "
          f"pos err RMS {r['err_rms_mm']:.2f}mm | osc(hp) RMS "
          f"{r['hp_rms_mm']:.2f}mm | angvel RMS {r['angvel_rms']:.2f}rad/s")
if agg["tilt_rms"]:
    print("MEAN over cubes: " + " | ".join(
        f"{k} {np.mean(v):.3f}" for k, v in agg.items()))
