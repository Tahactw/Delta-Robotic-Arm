"""Static safety contract for scripts/run_simulation.sh (#305). Never executed."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "run_simulation.sh"
REFERENCED = ["models/DeltaFixed/model.sdf", "worlds/delta_world.sdf",
              "scripts/run_inprocess.py"]


def errors(text):
    errs = []
    if not text.startswith("#!/usr/bin/env bash"):
        errs.append("bash shebang missing")
    if "set -euo pipefail" not in text:
        errs.append("set -euo pipefail missing")
    if not re.search(r"trap 'kill \$XVFB_PID[^']*' EXIT", text):
        errs.append("EXIT trap killing Xvfb PID missing")
    for ln in text.splitlines():
        if "rm -rf" in ln and 'rm -rf "$DELTA_FRAMES"' not in ln:
            errs.append(f"rm -rf not limited to quoted frames variable: {ln.strip()}")
    for bad in ("sudo", "curl", "| sh", "| bash"):
        if bad in text:
            errs.append(f"forbidden token present: {bad}")
    return errs


class RunSimulationStatic(unittest.TestCase):
    def setUp(self):
        self.text = SCRIPT.read_text()

    def test_script_safety(self):
        self.assertEqual(errors(self.text), [])

    def test_referenced_paths_exist(self):
        for p in REFERENCED:
            self.assertTrue((ROOT / p).exists(), p)

    def test_mutations_fail(self):
        no_trap = "\n".join(ln for ln in self.text.splitlines()
                            if not ln.startswith("trap "))
        self.assertTrue(errors(no_trap))
        unquoted = self.text.replace('rm -rf "$DELTA_FRAMES"', "rm -rf $DELTA_FRAMES")
        self.assertTrue(errors(unquoted))


if __name__ == "__main__":
    unittest.main()
