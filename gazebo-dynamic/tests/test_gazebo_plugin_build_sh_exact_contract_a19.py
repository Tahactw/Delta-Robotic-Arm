"""Exact static contract for gazebo-dynamic/plugin/build.sh (#695).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Static text only, never executed.
"""
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "plugin" / "build.sh"

EXPECTED_LINES = [
    "#!/bin/bash",
    "# Build DeltaControl plugin. Normal case: libgz-sim8-dev installed.",
    "# Fallback (broken -dev deps on this VM): headers extracted to /tmp/gzdev.",
    "set -e",
    'cd "$(dirname "$0")"',
    "if pkg-config --exists gz-sim8 2>/dev/null; then",
    "  g++ -O2 -shared -fPIC -std=c++17 DeltaControl.cc "
    "-o libDeltaControl.so \\",
    "    $(pkg-config --cflags --libs gz-sim8 gz-transport13 "
    "gz-msgs10 gz-plugin2 gz-math7)",
    "else",
    "  INC=$(for d in /tmp/gzdev/root/usr/include/gz/*/; do echo -I$d; done)",
    "  g++ -O2 -shared -fPIC -std=c++17 DeltaControl.cc "
    "-o libDeltaControl.so \\",
    "    $INC -I/tmp/gzdev/root/usr/include -L/tmp/gzdev/lib \\",
    "    -lgz-sim8 -lgz-transport13 -lgz-msgs10 -lgz-plugin2 -lgz-math7 \\",
    "    -lgz-common5 -lsdformat14 -lprotobuf -ltinyxml2",
    "fi",
    "echo built libDeltaControl.so",
]


class TestPluginBuildShExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.lines = cls.data.decode("utf-8").splitlines()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 758)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "64fcfdaf0ccf1e9ed163a0218c0ac60298100c20b9eca529e35736c3a1b27906")

    def test_structured_pins(self):
        self.assertEqual(len(self.lines), 16)
        self.assertEqual(self.lines, EXPECTED_LINES)


if __name__ == "__main__":
    unittest.main()
