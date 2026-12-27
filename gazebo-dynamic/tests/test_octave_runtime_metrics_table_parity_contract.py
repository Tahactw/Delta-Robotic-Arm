"""Static contract: octave runtime vs metrics_table parity (#763)."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RUNTIME = ROOT / "octave-pid-b" / "06-octave-runtime-A15.md"
TABLE = ROOT / "octave-pid-a" / "metrics_table.md"

RUNTIME_ANCHORS = [
    "# Octave PID-B — GNU Octave runtime / run-evidence support (Agent 15)",
    "Issue: #194",
    "`GNU Octave, version 8.4.0`",
    "`octave --no-gui octave-pid-b/octave_response_A16.m`",
    "marks absent series `not-measured`",
    "No Gazebo, no writes.",
    "Agent 15 own run remains not-measured",
]
TABLE_ANCHORS = [
    "# PD/PID metrics — Octave package (Agent 3, 2026-12-26 Cairo)",
    "GNU Octave 8.4.0",
    "PID rms 0.0250059 final 0.0080 | PD rms 0.0265816 final 0.0125",
    "`octave --no-gui octave-pid-a/pid_pd_response.m`",
    "labelled analytic — not measured",
    "## Layer A — analytic regenerated (pid_pd_metrics.py equations)",
    "## Layer C — measured Gazebo seed gates",
    "**PD seed42 missing**",
    "not re-measured here",
]
# Anchors both documents must agree on.
SHARED = ["GNU Octave", "8.4.0", "octave --no-gui"]


def check(runtime, table):
    errors = []
    for anchor in RUNTIME_ANCHORS:
        if anchor not in runtime:
            errors.append(f"runtime anchor missing {anchor!r}")
    for anchor in TABLE_ANCHORS:
        if anchor not in table:
            errors.append(f"table anchor missing {anchor!r}")
    for anchor in SHARED:
        if anchor not in runtime or anchor not in table:
            errors.append(f"shared anchor missing {anchor!r}")
    # Analytic-vs-measured separation stated in the table layers.
    if table.find("Layer A") > table.find("Layer C"):
        errors.append("analytic layer must precede measured layer")
    return errors


class TestOctaveRuntimeMetricsTableParityContract(unittest.TestCase):
    def setUp(self):
        self.runtime = RUNTIME.read_text()
        self.table = TABLE.read_text()

    def test_contract(self):
        self.assertEqual(check(self.runtime, self.table), [])

    def test_mutations_fail(self):
        self.assertTrue(check(
            self.runtime.replace("version 8.4.0", "version 9.0.0"),
            self.table))
        self.assertTrue(check(
            self.runtime,
            self.table.replace("octave --no-gui", "octave")))
        self.assertTrue(check(
            self.runtime,
            self.table.replace("labelled analytic — not measured",
                               "labelled measured")))


if __name__ == "__main__":
    unittest.main()
