"""Exact static contract for gazebo-dynamic/scripts/kinematics.py (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never imports/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "kinematics.py"


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 2427
    assert hashlib.sha256(data).hexdigest() == (
        "1eacd27e97f2d6783428cf910ba14f68f617d2438e0c0a39f00a98e36b61ed47"
    )


def test_structured_pins():
    text = SRC.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert len(lines) == 52
    assert lines[:5] == [
        "import numpy as np",
        "Rb, Rp, L1, L2 = 0.07465, 0.0347, 0.1299, 0.3157",
        "ZB = 0.62",
        "PHIS = np.deg2rad([90., 210., 330.])",
        "def ik(p):",
    ]
    assert lines[5] == (
        '    """p platform centre (world). Returns joint angles q '
        "(rad, rotation about"
    )
    assert lines[9] == (
        "    or for a finite point outside the reachable workspace.\"\"\""
    )
    for anchor in (
        "    if p.shape != (3,) or not np.all(np.isfinite(p)):",
        '        raise ValueError(f"invalid point {p}: expected three finite coordinates")',
        "        S = Rb*u + np.array([0,0,ZB])",
        "        A = p + Rp*u",
        "        # elbow E = S + L1*(a*u - b*k), a^2+b^2=1, |E-A|=L2 ; q=atan2(b,a)",
        "        if abs(dt) > L2: raise ValueError(f\"unreachable {p}\")",
        "        L2e = np.sqrt(max(L2**2 - dt**2, 0.0))",
        "        c = (L1**2 + du**2 + dz**2 - L2e**2) / (2*L1)",
        "        if r2 < 1e-12: raise ValueError(f\"unreachable {p}\")",
        "        if h2 < -1e-12: raise ValueError(f\"unreachable {p}\")",
        "        h2 = max(h2, 0.0)  # tolerate fp dust on the reach boundary",
        "        e = max(cands, key=lambda v: v[0])  # larger radial component",
        "        qs.append(np.arctan2(b,a))",
        "        elbows.append(S + L1*(a*u - b*np.array([0,0,1.])))",
        "    if not np.all(np.isfinite(qs)): raise ValueError(f\"unreachable {p}\")",
        "    return qs, elbows",
    ):
        assert anchor in lines
    assert lines[-6:] == [
        'if __name__=="__main__":',
        "    for p in [(0,0,0.32),(0.08,0,0.28),(-0.08,0.05,0.25),(0,0,0.25)]:",
        "        q,e=ik(p); print(p, np.rad2deg(q).round(2))",
        "        for i,phi in enumerate(PHIS):",
        "            u=np.array([np.cos(phi),np.sin(phi),0]); A=np.array(p)+Rp*u",
        "            print(i, round(np.linalg.norm(e[i]-A),5))",
    ]
