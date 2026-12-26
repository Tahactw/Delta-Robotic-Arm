"""Static contract test for DeltaControl.cc constants (Delta #364).

Read-only: parses source text, no simulation/dynamics/compile.
Contract (SPEC/docs): effort cap 1.40 N*m, suction law 180/10,
PID gains kp=8, kd=0.55, ki=1.2.
Agent 16, 2026-12-26 EET (Cairo).
"""
import pathlib, re

SRC = pathlib.Path(__file__).resolve().parents[1] / "plugin" / "DeltaControl.cc"

def _text():
    return SRC.read_text(encoding="utf-8", errors="replace")

def test_effort_cap():
    assert "std::clamp(u, -1.40, 1.40)" in _text()

def test_suction_law_180_10():
    t = _text()
    assert "180.0 * err + 10.0 * (velCup - vel)" in t
    assert "900" not in t.split("lateral 900")[0].split("F =")[-1]  # no k900 law

def test_pid_gains():
    assert "double kp_{8.0}, kd_{0.55}, ki_{1.2}" in _text()

if __name__ == "__main__":
    test_effort_cap(); test_suction_law_180_10(); test_pid_gains()
    print("PASS plugin constants contract")
