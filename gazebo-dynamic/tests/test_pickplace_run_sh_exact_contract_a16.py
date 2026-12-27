"""Exact static contract for pickplace/run.sh (Delta #800).
Agent 16, 2026-12-27 EET (Cairo). Static bytes only, never execute source.
"""
import hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / "pickplace/run.sh"
ORDERED = ["export GZ_SIM_RESOURCE_PATH=", "export SDF_PATH=", "export LIBGL_ALWAYS_SOFTWARE=1",
 "bullet-plugin", "dartsim-plugin", "ogre2", "libgz-sim8-", "libPickPlace.so",
 "export GZ_SIM_PHYSICS_ENGINE_PATH=", "export GZ_RENDERING_PLUGIN_PATH=",
 "export GZ_SIM_SYSTEM_PLUGIN_PATH=", "python3 scripts/gen_world.py",
 "gz sdf -k worlds/pickplace.sdf", "Xvfb :99", "export DISPLAY=:99",
 "timeout 1500 python3 scripts/main.py", "python3 scripts/compose_video.py",
 "ffmpeg -y", "libx264", "yuv420p", "-r 30"]

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 1545, len(b)
    assert hashlib.sha256(b).hexdigest() == "645782c5294782b9635ff69a7dbf2f0f7a99b465703d3895910eebc230e969e1"
    t = b.decode(); lines = t.splitlines()
    assert len(lines) == 36, len(lines)
    assert lines[0] == "#!/usr/bin/env bash"
    assert lines[-1] == 'echo "video: $PWD/delta_pickplace.mp4"'
    pos = [t.index(s) for s in ORDERED]
    assert pos == sorted(pos), pos

if __name__ == "__main__":
    test_contract()
    print("PASS pickplace run.sh exact contract")
