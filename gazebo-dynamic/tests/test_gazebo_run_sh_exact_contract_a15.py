"""Static exact-pin contract gazebo-dynamic/run.sh (#691)."""
import hashlib, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "run.sh"
EXPECTED_SIZE = 1561
EXPECTED_SHA256 = "b6269547f48c17067935d4c4e02265c581ff9a55afaa6b23ed3d3839a2c4653c"
HEADINGS = ['#!/bin/bash', '# Delta Robot Gazebo dynamic pick & place (own implementation)', 'set -e', 'cd "$(dirname "$0")"', 'SEED=${SEED:-7}; CUBES=${CUBES:-6}; BELT=${BELT:-0.10}', 'export LIBGL_ALWAYS_SOFTWARE=${LIBGL_ALWAYS_SOFTWARE:-1}', 'PLUG=/tmp/delta_gz_plugins; mkdir -p "$PLUG" results', 'for f in /usr/lib/*/gz-physics-*/engine-plugins/libgz-physics*-dartsim-plugin.so.*; do', '  [ -e "$f" ] && ln -sf "$f" "$PLUG/libgz-physics-dartsim-plugin.so"; done', 'for f in /usr/lib/*/gz-physics-*/engine-plugins/libgz-physics*-bullet-plugin.so.*; do', '  [ -e "$f" ] && ln -sf "$f" "$PLUG/libgz-physics-bullet-plugin.so"; done', 'for f in /usr/lib/*/gz-rendering-*/engine-plugins/libgz-rendering*-ogre2.so.*; do', '  [ -e "$f" ] && ln -sf "$f" "$PLUG/libgz-rendering-ogre2.so"; done', 'for f in /usr/lib/*/libgz-sim8-*-system.so.*; do', '  [ -e "$f" ] || continue', '  base=$(basename "$f" | sed \'s/^libgz-sim8-/gz-sim-/; s/\\.so\\..*//\')', '  ln -sf "$f" "$PLUG/lib${base}.so"; done', 'export GZ_SIM_PHYSICS_ENGINE_PATH="$PLUG"', 'export GZ_RENDERING_PLUGIN_PATH="$PLUG"', 'export GZ_SIM_SYSTEM_PLUGIN_PATH="$PLUG:$PWD/plugin"', 'if [ -z "$DISPLAY" ]; then', '  Xvfb :99 -screen 0 1280x960x24 >/dev/null 2>&1 &', '  export DISPLAY=:99; sleep 1', 'fi', 'python3 scripts/gen_world.py --seed "$SEED" --cubes "$CUBES"', 'gz sdf -k worlds/pickplace.sdf', 'python3 scripts/main.py --seed "$SEED" --cubes "$CUBES" --belt "$BELT"', 'ffmpeg -y -v error -i results/delta_gazebo.mp4 -c:v libx264 -pix_fmt yuv420p -movflags +faststart results/delta_gazebo_h264.mp4', 'mv results/delta_gazebo_h264.mp4 results/delta_gazebo.mp4', 'echo "Video: results/delta_gazebo.mp4"']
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
