"""Static exact-pin contract scripts/run_simulation.sh (#699)."""
import hashlib, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "scripts" / "run_simulation.sh"
EXPECTED_SIZE = 2141
EXPECTED_SHA256 = "31fc898653ce57b220c307313a60cb3ae41f5dcec4b1813a512411290637c6d4"
HEADINGS = ['#!/usr/bin/env bash', '# Run the corrected delta simulation headless, drive a circular', '# trajectory, and record the Gazebo camera to an mp4.', '# Requires: Gazebo Harmonic (gz-sim8 + Bullet physics + ogre2 rendering),', '# python3-gz-sim8 / python3-gz-transport13 / python3-gz-msgs10, Pillow,', '# Xvfb, ffmpeg.', '#', '# The server, joint publishers and camera subscriber run in one Python', '# process (scripts/run_inprocess.py): gz-transport discovery needs UDP', '# multicast, which many containers block, while in-process delivery works.', 'set -euo pipefail', 'cd "$(dirname "$0")/.."', 'export GZ_SIM_RESOURCE_PATH="$PWD/models${GZ_SIM_RESOURCE_PATH:+:$GZ_SIM_RESOURCE_PATH}"', 'export SDF_PATH="$PWD/models"', 'export LIBGL_ALWAYS_SOFTWARE=1', '# Some distro packages ship versioned plugin filenames; expose unversioned names.', 'PLUG=/tmp/delta_gz_plugins; mkdir -p "$PLUG"', 'for f in /usr/lib/*/gz-physics-*/engine-plugins/libgz-physics*-bullet-plugin.so.*; do', '  [ -e "$f" ] && ln -sf "$f" "$PLUG/libgz-physics-bullet-plugin.so"', 'done', 'for f in /usr/lib/*/gz-rendering-*/engine-plugins/libgz-rendering*-ogre2.so.*; do', '  [ -e "$f" ] && ln -sf "$f" "$PLUG/libgz-rendering-ogre2.so"', 'done', 'for f in /usr/lib/*/libgz-sim8-*-system.so.*; do', '  [ -e "$f" ] || continue', '  base=$(basename "$f" | sed \'s/^libgz-sim8-/gz-sim-/; s/\\.so\\..*//\')', '  ln -sf "$f" "$PLUG/lib${base}.so"', 'done', 'export GZ_SIM_PHYSICS_ENGINE_PATH="$PLUG${GZ_SIM_PHYSICS_ENGINE_PATH:+:$GZ_SIM_PHYSICS_ENGINE_PATH}"', 'export GZ_RENDERING_PLUGIN_PATH="$PLUG${GZ_RENDERING_PLUGIN_PATH:+:$GZ_RENDERING_PLUGIN_PATH}"', 'export GZ_SIM_SYSTEM_PLUGIN_PATH="$PLUG${GZ_SIM_SYSTEM_PLUGIN_PATH:+:$GZ_SIM_SYSTEM_PLUGIN_PATH}"', 'OUT="${1:-/tmp/delta_gazebo_motion.mp4}"', 'export DELTA_FRAMES=/tmp/delta_frames', 'rm -rf "$DELTA_FRAMES"; mkdir -p "$DELTA_FRAMES"', '', 'Xvfb :99 -screen 0 1280x960x24 2>/dev/null &', 'XVFB_PID=$!', 'export DISPLAY=:99', "trap 'kill $XVFB_PID 2>/dev/null || true' EXIT", 'sleep 1', '', 'gz sdf -k models/DeltaFixed/model.sdf', 'gz sdf -k worlds/delta_world.sdf', '', 'python3 scripts/run_inprocess.py', 'ffmpeg -y -v error -framerate 30 -pattern_type glob -i "$DELTA_FRAMES/frame_*.png" \\', '  -c:v libx264 -pix_fmt yuv420p -r 30 "$OUT"', 'echo "video: $OUT"']
def errors(text):
    errs=[]
    raw=text.encode()
    if len(raw)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-source pin differs")
    if HEADINGS:
        heads=text.splitlines()
        if heads!=HEADINGS: errs.append(f"headings: {heads}")
    return errs
class Exact(unittest.TestCase):
    def setUp(self): self.text=SRC.read_text()
    def test_contract(self): self.assertEqual(errors(self.text),[])
    def test_mutations_fail(self):
        for app in ["Verified canonical.\n","تم التحقق.\n","extra line\n"]:
            self.assertTrue(errors(self.text+app),app)
        lines=self.text.splitlines(keepends=True)
        self.assertTrue(errors("".join(lines[1:])))
        self.assertTrue(errors("".join(lines[1:]+lines[:1])))
        self.assertTrue(errors(self.text+lines[0]))
        # same-length rewording of first alphabetic char
        t=list(self.text)
        for i,c in enumerate(t):
            if c.isalpha(): t[i]="X" if c!="X" else "Y"; break
        self.assertTrue(errors("".join(t)))
if __name__=="__main__": unittest.main()
