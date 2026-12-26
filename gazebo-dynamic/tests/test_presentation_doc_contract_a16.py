"""Static PRESENTATION.md contract (Delta #403). Read-only.
Agent 16, 2026-12-26 EET (Cairo)."""
import pathlib
ROOT=pathlib.Path(__file__).resolve().parents[2]
T=(ROOT/"pickplace"/"PRESENTATION.md").read_text(encoding="utf-8")
def test_legacy_results():
    for s in ["seed 7, one continuous take","6 cubes (2 red, 2 green, 2 blue)","6/6 picked and sorted","50 mm/s constant","4.7 s per cube","1280×720, 30 fps, 32.4 s"]: assert s in T
def test_bounds():
    for s in ["only a\ncamera","HSV colour segmentation (hue-wrap for red)","rendered camera frames only","5–10 mm","scoring\n  only; control uses camera data exclusively","robot\n   links are kinematic (exact IK)","not simulated","capped force model, not airflow simulation"]: assert s in T
if __name__=="__main__":
    test_legacy_results();test_bounds();print("PASS presentation contract")
