"""Exact static contract for octave-pid-B final report/video (Delta #365, SWAP A17->A16).
Agent 16, 2026-12-27 EET (Cairo). Static bytes only, no Octave/Gazebo rerun.
"""
import hashlib, pathlib

ROOT = pathlib.Path(__file__).resolve().parents[1]
REPORT = ROOT / "octave-pid-b/final/FINAL-REPORT-octave-pid-B.md"
VIDEO = ROOT / "octave-pid-b/final/octave-pid-B-final-evidence.mp4"
PINS = {
    REPORT: (4266, "92fd83975938d795544844ae8030110effeab5080da4a3916db1f0a7a874c963"),
    VIDEO: (357954, "d1cdf67fcce2328ea0e9ace0e7741dd4b9fe7e3c0205a1b1253e591cfa0ef9fe"),
}

def test_contract():
    for path, (size, sha) in PINS.items():
        b = path.read_bytes()
        assert len(b) == size, (path, len(b))
        assert hashlib.sha256(b).hexdigest() == sha, path
    text = REPORT.read_text(encoding="utf-8")
    for needle in ("pid_compare.json", "control_log_seed7.csv", "control_log_seed42.csv",
                   "GNU Octave 8.4.0", "octave-pid-B-final-evidence.mp4",
                   "357,954 bytes", PINS[VIDEO][1], "PD (ki=0) Gazebo",
                   "bench/analytic only", "No new Gazebo simulation"):
        assert needle in text, needle
    assert text.count("not-measured") >= 5

if __name__ == "__main__":
    test_contract()
    print("PASS octave-pid-B final exact contract")
