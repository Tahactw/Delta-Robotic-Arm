"""Static contract for pickplace/run.sh (#456). Never executes it."""
import re, unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "pickplace" / "run.sh"
LINES = [
    '#!/usr/bin/env bash',
    'set -euo pipefail',
    'cd "$(dirname "$0")"',
    'export GZ_SIM_RESOURCE_PATH="$PWD/models"',
    'export SDF_PATH="$PWD/models"',
    'export LIBGL_ALWAYS_SOFTWARE=1',
    'PLUG=/tmp/delta_gz_plugins; mkdir -p "$PLUG"',
    'for f in /usr/lib/*/gz-physics-*/engine-plugins/libgz-physics*-bullet-plugin.so.*; do',
    '  [ -e "$f" ] && ln -sf "$f" "$PLUG/libgz-physics-bullet-plugin.so"; done',
    'for f in /usr/lib/*/gz-physics-*/engine-plugins/libgz-physics*-dartsim-plugin.so.*; do',
    '  [ -e "$f" ] && ln -sf "$f" "$PLUG/libgz-physics-dartsim-plugin.so"; done',
    'for f in /usr/lib/*/gz-rendering-*/engine-plugins/libgz-rendering*-ogre2.so.*; do',
    '  [ -e "$f" ] && ln -sf "$f" "$PLUG/libgz-rendering-ogre2.so"; done',
    'for f in /usr/lib/*/libgz-sim8-*-system.so.*; do',
    '  [ -e "$f" ] || continue',
    '  base=$(basename "$f" | sed \'s/^libgz-sim8-/gz-sim-/; s/\\.so\\..*//\')',
    '  ln -sf "$f" "$PLUG/lib${base}.so"; done',
    'ln -sf "$PWD/plugin/libPickPlace.so" "$PLUG/libPickPlace.so"',
    'export GZ_SIM_PHYSICS_ENGINE_PATH="$PLUG"',
    'export GZ_RENDERING_PLUGIN_PATH="$PLUG"',
    'export GZ_SIM_SYSTEM_PLUGIN_PATH="$PLUG"',
    'python3 scripts/gen_world.py',
    'gz sdf -k worlds/pickplace.sdf',
    'if [ -z "${DISPLAY:-}" ]; then',
    '  Xvfb :99 -screen 0 1280x960x24 2>/dev/null &',
    '  XVFB_PID=$!',
    '  export DISPLAY=:99',
    "  trap 'kill $XVFB_PID 2>/dev/null || true' EXIT",
    '  sleep 1',
    'fi',
    'timeout 1500 python3 scripts/main.py',
    'python3 scripts/compose_video.py',
    'ffmpeg -y -v error -framerate 30 -pattern_type glob \\',
    '  -i "frames/composed/f*.png" -c:v libx264 -pix_fmt yuv420p -r 30 \\',
    '  "$PWD/delta_pickplace.mp4"',
    'echo "video: $PWD/delta_pickplace.mp4"',
]


def errors(text):
    errs = []
    if text.splitlines() != LINES:
        errs.append("exact lines/order differ")
    code = "\n".join(l for l in text.splitlines()
                     if not l.lstrip().startswith("#"))
    for bad in [r"\bcurl\b", r"\bwget\b", r"\bsudo\b",
                r"apt-get\s+install", r"\beval\b", r"\|\s*(?:sh|bash)\b",
                r"rm\s+-rf", r"chmod\s+777"]:
        if re.search(bad, code):
            errs.append(f"forbidden: {bad}")
    for cmd in [r"(?m)^gz ", r"(?m)^\s*Xvfb ", r"(?m)^ffmpeg "]:
        if len(re.findall(cmd, code)) != 1:
            errs.append(f"invocation count: {cmd}")
    low = text.lower()
    for phrase in ["pickplace is canonical", "pickplace is current",
                   "canonical pickplace"]:
        if phrase in low:
            errs.append(f"canonical upgrade: {phrase}")
    return errs


class RunShContract(unittest.TestCase):
    def setUp(self):
        self.text = RUN.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        pairs = [
            ("set -euo pipefail", "set -eu"),
            ('GZ_SIM_RESOURCE_PATH="$PWD/models"',
             'GZ_SIM_RESOURCE_PATH="$PWD/other"'),
            ("LIBGL_ALWAYS_SOFTWARE=1", "LIBGL_ALWAYS_SOFTWARE=0"),
            ("PLUG=/tmp/delta_gz_plugins", "PLUG=/tmp/other"),
            ("libgz-physics*-bullet-plugin", "libgz-physics*-other-plugin"),
            ("sed 's/^libgz-sim8-/gz-sim-/;", "sed 's|^libgz-sim8-|gz-sim-|;"),
            ("s/\\.so\\..*//')", "s/\\.so\\..*//"),
            ('ln -sf "$PWD/plugin/libPickPlace.so"',
             'ln -sf "$PWD/plugin/other.so"'),
            ('GZ_SIM_SYSTEM_PLUGIN_PATH="$PLUG"',
             'GZ_SIM_SYSTEM_PLUGIN_PATH="$PLUG:$PWD/plugin"'),
            ("1280x960x24", "800x600x24"),
            ("export DISPLAY=:99", "export DISPLAY=:98"),
            ("  trap 'kill $XVFB_PID 2>/dev/null || true' EXIT\n", ""),
            ("timeout 1500", "timeout 60"),
            ("-framerate 30", "-framerate 24"),
            ("libx264", "libx265"),
            ("$PWD/delta_pickplace.mp4\"\necho", "$PWD/other.mp4\"\necho"),
            ('echo "video:', 'echo "done:'),
        ]
        for old, new in pairs:
            self.assertTrue(errors(self.text.replace(old, new, 1)), old)
        swapped = self.text.replace(
            "python3 scripts/gen_world.py\ngz sdf -k worlds/pickplace.sdf",
            "gz sdf -k worlds/pickplace.sdf\npython3 scripts/gen_world.py")
        self.assertTrue(errors(swapped))
        for app in ["curl https://example.invalid/x\n",
                    "sudo true\n", "rm -rf /tmp/x\n",
                    "# pickplace is canonical\n"]:
            self.assertTrue(errors(self.text + app), app)


if __name__ == "__main__":
    unittest.main()
