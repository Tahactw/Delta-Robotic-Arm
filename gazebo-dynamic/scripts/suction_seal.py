#!/usr/bin/env python3
"""Analytic before/after for sealed suction, Issue #83 (Agent 4).

Root cause of lateral slide: the plugin damped the cube's *absolute*
velocity (F = k*err - c*v_cube). During a carry at steady speed the
spring must first stretch until k*err balances c*v, so the cube lags
the cup by ~c*v/k (measured on seeds 7/42: mean serr 8-10 mm,
p95 18-20 mm, SUCTION_TIGHTNESS.md). A sealed cup damps motion
*relative to the cup*: F = k*err + c*(v_cup - v_cube), same k, c and
8 N cap. This point-mass model (gravity-compensated, lateral axis)
quantifies that one change; it is not a substitute for the Gazebo
seed 7+42 gate, which Dash runs.
"""
import math

K_N_PER_M = 180.0     # plugin spring, unchanged
C_N_S_PER_M = 10.0    # plugin damping, unchanged
CAP_N = 8.0           # plugin suction cap at 50 g default, unchanged
MASS_KG = 0.05


def simulate_lateral(law, distance=0.30, duration=1.2, settle=0.6,
                     dt=0.001, mass=MASS_KG):
    """Cube lag behind a smoothstep-moving cup target, lateral axis.

    law: "absolute" (before) or "sealed" (relative damping, after).
    Returns mean/p95/max lag in mm and peak |force| in N.
    """
    if law not in ("absolute", "sealed"):
        raise ValueError(f"unknown law {law!r}")
    for name, v in (("distance", distance), ("duration", duration),
                    ("dt", dt), ("mass", mass)):
        if not math.isfinite(v) or v <= 0:
            raise ValueError(f"{name} must be positive finite, got {v!r}")

    def cup(t):
        s = min(max(t / duration, 0.0), 1.0)
        x = distance * (3 * s * s - 2 * s ** 3)
        v = distance * (6 * s - 6 * s * s) / duration if 0 < s < 1 else 0.0
        return x, v

    x = v = 0.0
    lags, peak_f = [], 0.0
    for i in range(int((duration + settle) / dt)):
        cx, cv = cup(i * dt)
        err = cx - x
        if law == "absolute":
            force = K_N_PER_M * err - C_N_S_PER_M * v
        else:
            force = K_N_PER_M * err + C_N_S_PER_M * (cv - v)
        force = max(-CAP_N, min(CAP_N, force))
        peak_f = max(peak_f, abs(force))
        v += force / mass * dt
        x += v * dt
        lags.append(abs(cx - x))
    ordered = sorted(lags)
    return {
        "law": law,
        "mean_mm": sum(lags) / len(lags) * 1000.0,
        "p95_mm": ordered[min(len(ordered) - 1, int(0.95 * len(ordered)))] * 1000.0,
        "max_mm": max(lags) * 1000.0,
        "peak_force_n": peak_f,
        "final_mm": lags[-1] * 1000.0,
    }


def main():
    print("Sealed-suction lateral slide, analytic point-mass model")
    print("(0.30 m smoothstep carry in 1.2 s + 0.6 s settle, k=180, c=10, cap 8 N)")
    for law, label in (("absolute", "before (absolute damping)"),
                       ("sealed", "after  (relative damping)")):
        r = simulate_lateral(law)
        print(f"{label}: mean {r['mean_mm']:.2f} mm  p95 {r['p95_mm']:.2f} mm  "
              f"max {r['max_mm']:.2f} mm  peakF {r['peak_force_n']:.2f} N")
    print("Seed 7+42 Gazebo gate still required (Dash environment).")


if __name__ == "__main__":
    main()
