"""Static contract for pickplace/plugin/build.sh (#454). Never executes it."""
import re, unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BUILD = ROOT / "pickplace" / "plugin" / "build.sh"
LINES = [
    "#!/usr/bin/env bash",
    "# Build libPickPlace.so. Headers come from -dev .debs extracted to",
    "# /tmp/gzdev/root (libgz-sim8-dev cannot be installed directly on this",
    "# VM: broken hatch-version deps; see ENV.md). Recreate with:",
    "#   mkdir -p /tmp/gzdev && cd /tmp/gzdev",
    "#   apt-get download libgz-sim8-dev libgz-transport13-core-dev \\",
    "#     libgz-transport13-parameters-dev libgz-msgs10-dev \\",
    "#     libgz-plugin2-dev libgz-math7-dev libgz-common5-core-dev \\",
    "#     libgz-common5-events-dev libgz-common5-profiler-dev \\",
    "#     libgz-utils2-dev libsdformat14-dev libprotobuf-dev \\",
    "#     libtinyxml2-dev libgz-rendering8-ogre2-dev",
    '#   mkdir -p root; for d in *.deb; do dpkg-deb -x "$d" root; done',
    "set -euo pipefail",
    'cd "$(dirname "$0")"',
    "INC=/usr/include",
    '[ -d "$INC/gz/sim8" ] || INC=/tmp/gzdev/root/usr/include',
    "g++ -std=c++17 -O2 -fPIC -shared \\",
    '  -I"$INC" -I"$INC/gz/sim8" -I"$INC/gz/transport13" -I"$INC/gz/msgs10" \\',
    '  -I"$INC/gz/plugin2" -I"$INC/gz/math7" -I"$INC/gz/common5" \\',
    '  -I"$INC/gz/utils2" -I"$INC/gz/sdformat14" \\',
    "  PickPlace.cc -o libPickPlace.so \\",
    "  /usr/lib/x86_64-linux-gnu/libgz-sim8.so.8 \\",
    "  /usr/lib/x86_64-linux-gnu/libgz-transport13.so.13 \\",
    "  /usr/lib/x86_64-linux-gnu/libgz-msgs10.so.10 \\",
    "  /usr/lib/x86_64-linux-gnu/libgz-math7.so.7 \\",
    "  /usr/lib/x86_64-linux-gnu/libgz-plugin2.so.2 \\",
    "  /usr/lib/x86_64-linux-gnu/libsdformat14.so.14",
    'echo "built plugin/libPickPlace.so"',
]
INCLUDES = ["$INC", "$INC/gz/sim8", "$INC/gz/transport13", "$INC/gz/msgs10",
            "$INC/gz/plugin2", "$INC/gz/math7", "$INC/gz/common5",
            "$INC/gz/utils2", "$INC/gz/sdformat14"]
SONAMES = ["libgz-sim8.so.8", "libgz-transport13.so.13",
           "libgz-msgs10.so.10", "libgz-math7.so.7",
           "libgz-plugin2.so.2", "libsdformat14.so.14"]


def errors(text):
    errs = []
    if text.splitlines() != LINES:
        errs.append("exact lines differ")
    code = "\n".join(l for l in text.splitlines()
                     if not l.lstrip().startswith("#"))
    if re.findall(r'-I"([^"]+)"', code) != INCLUDES:
        errs.append("include order differs")
    if re.findall(r"lib[\w-]+\.so\.\d+", code) != SONAMES:
        errs.append("sonames differ")
    if len(re.findall(r"(?m)^g\+\+", code)) != 1:
        errs.append("not exactly one g++")
    for bad in [r"\bcurl\b", r"\bwget\b", r"\bsudo\b",
                r"apt-get\s+install", r"rm\s+-rf"]:
        if re.search(bad, code):
            errs.append(f"forbidden: {bad}")
    if re.findall(r"-o\s+(\S+)", code) != ["libPickPlace.so"]:
        errs.append("output differs")
    return errs


class BuildShContract(unittest.TestCase):
    def setUp(self):
        self.text = BUILD.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        for old, new in [("set -euo pipefail\n", ""),
                         ("-std=c++17", "-std=c++20"),
                         (" -fPIC", ""), (" -shared", ""),
                         (' -I"$INC/gz/math7"', ""),
                         ("libgz-sim8.so.8", "libgz-sim8.so.9"),
                         ("-o libPickPlace.so", "-o other.so"),
                         ('[ -d "$INC/gz/sim8" ] || '
                          'INC=/tmp/gzdev/root/usr/include\n', "")]:
            self.assertTrue(errors(self.text.replace(old, new, 1)), old)
        for app in ["curl https://example.invalid/x\n",
                    "sudo apt-get install libgz-sim8-dev\n",
                    "g++ -shared Other.cc -o other.so\n"]:
            self.assertTrue(errors(self.text + app), app)


if __name__ == "__main__":
    unittest.main()
