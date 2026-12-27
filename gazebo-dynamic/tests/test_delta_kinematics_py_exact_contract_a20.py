"""Exact static contract for scripts/delta_kinematics.py (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never imports/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import re

SRC = (
    pathlib.Path(__file__).resolve().parents[2]
    / "scripts" / "delta_kinematics.py"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 2490
    assert hashlib.sha256(data).hexdigest() == (
        "e25ef9f3e2b2072a9ba7a45515abf7c5f6c6fc564171ab61a43692649d16a107"
    )


def test_structured_pins():
    text = SRC.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert len(lines) == 61
    assert lines[0] == (
        '"""Delta geometry measured from Taha\'s STEP assembly '
        "(Delta X 1.STEP)."
    )
    assert lines[-1] == (
        "        print(p, [round(math.degrees(t), 1) "
        "for t in inverse_kinematics(p)])"
    )
    for fact in (
        "STEP coords: Y-up, mm, delta axis at (x=154, z=138.5).",
        "motor/output-shaft pivot  radius 75 mm, height y=58 mm",
        "upper-arm tip / rod top   radius 203.4 mm, y=38 mm",
        "effector rod anchors      radius 34.8 mm, y=-229.7 mm",
        "forearm rod length        316.4 mm (anchor to anchor)",
        "arm azimuths (STEP XZ)    60, -60, 180 deg",
        "pivot height z=0.358 m, effector home z=0.0703 m.",
    ):
        assert fact in text
    assert [l for l in lines if l.startswith("import ")] == ["import math"]
    constants = re.findall(r"^([A-Z_]+) = (.+)$", text, flags=re.MULTILINE)
    assert constants == [
        ("R_BASE", "0.075"),
        ("R_EFF", "0.0348"),
        ("L_UPPER", "0.1299"),
        ("L_FORE", "0.3164"),
        ("Z_BASE", "0.358          # pivot plane height in world (m)"),
        ("ROD_OFFSET", "0.0286     # tangential half-spacing of each rod pair (m)"),
        ("PHIS", "[math.radians(a) for a in (-60, 60, 180)]"),
        ("THETA_HOME", "math.radians(8.86)   # upper-arm pitch below horizontal"),
        ("EFF_HOME_Z", "0.0703               # effector anchor plane height at home"),
    ]
    assert re.findall(r"^def (\w+)\(", text, flags=re.MULTILINE) == [
        "elbow", "inverse_kinematics",
    ]
    assert "if -0.3 <= x <= 1.5]" in text
    assert (
        'raise ValueError(f"target {p} unreachable for arm phi={phi}")'
        in text
    )
    assert 'if __name__ == "__main__":' in lines
    for point in (
        "home = (0.0, 0.0, EFF_HOME_Z)",
        'print("home thetas (deg):"',
        "for p in [(0.04, 0, EFF_HOME_Z), (0, 0.04, EFF_HOME_Z + 0.015),",
        "(-0.04, -0.02, EFF_HOME_Z - 0.015)]:",
    ):
        assert point in text
