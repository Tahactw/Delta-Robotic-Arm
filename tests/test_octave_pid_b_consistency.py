"""Cross-artifact consistency: octave-pid-b docs vs pid_compare.json (#367).

Static only. No simulation, no invented numbers.
"""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "gazebo-dynamic/results/pid_compare.json"
DOCS = [
    "octave-pid-b/01-data-inventory-A15.md",
    "octave-pid-b/04-metrics-A19.md",
    "octave-pid-b/05-verification-A20.md",
    "octave-pid-b/06-octave-runtime-A15.md",
    "octave-pid-b/graphs-A17/README-A17.md",
    "octave-pid-b/final/FINAL-REPORT-octave-pid-B.md",
]


def _docs():
    return {p: (ROOT / p).read_text(encoding="utf-8") for p in DOCS}


def test_bench_values_match_source_after_rounding():
    bench = json.loads(SRC.read_text())["bench_step"]
    verif = _docs()["octave-pid-b/05-verification-A20.md"]
    final = _docs()["octave-pid-b/final/FINAL-REPORT-octave-pid-B.md"]
    for case in bench.values():
        # 2-decimal rounding as stated in the verification table
        assert f"{case['overshoot_pct']:.2f}" in verif
        assert f"{case['settling_s']:.3f}" in verif
        assert f"{case['settling_s']:.3f}" in final
        assert case["peak_torque_nm"] == 1.4


def test_gains_match_source():
    gains = json.loads(SRC.read_text())["gains"]
    assert gains == {"kp": 8.0, "kd": 0.55, "ki_pid": 1.2,
                     "ki_pd": 0.0, "cap_nm": 1.4}
    inv = _docs()["octave-pid-b/01-data-inventory-A15.md"]
    assert "kp=8.0" in inv and "ki_pd=0.0" in inv


def test_not_measured_bounds_explicit():
    docs = _docs()
    for path, text in docs.items():
        low = text.lower()
        assert "not-measured" in low or "not measured" in low, path


def test_no_pd_gazebo_claim():
    for path, text in _docs().items():
        for line in text.splitlines():
            low = line.lower()
            if "pd" in low and "gazebo" in low and "measured" in low:
                assert ("not" in low or "no " in low or "never" in low
                        or "analytic" in low), f"{path}: {line}"
