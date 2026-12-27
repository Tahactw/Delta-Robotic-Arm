"""Static contract: octave-pid-b inventory/metrics labelling (#762)."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
INVENTORY = ROOT / "octave-pid-b" / "01-data-inventory-A15.md"
METRICS = ROOT / "octave-pid-b" / "04-metrics-A19.md"

INVENTORY_ANCHORS = [
    "# Octave PID-B — project-data inventory and source trace (Agent 15)",
    "Issue: #185",
    "Existing project data only. No new Gazebo/simulation run (sim HOLD), "
    "no invented numbers.",
    "`not-measured` = absent from the cited source.",
    "## Measured vs not-measured",
    "never present analytic values as Gazebo-measured",
    "mark PD Gazebo response `not-measured`",
    "kp=8, kd=0.55, ki=1.2, cap 1.40 N·m",
]
METRICS_ANCHORS = [
    "# PD/PID metrics table — Agent 19 (octave-pid-B, Issue #188)",
    "Existing Delta project data only. No new Gazebo simulation (HOLD).",
    "Absent metrics\nare explicit `not-measured`.",
    "## Measured (Gazebo reference runs, current plugin = PID ki=1.2)",
    "## Analytic (single-joint step, NOT Gazebo-measured)",
    "not Gazebo-measured",
    "| All measured metrics | PD (ki=0) | any seed | not-measured |",
    "Analytic rows must not fill measured PID-B cells.",
    "## Gaps (explicit)",
]
# Claims neither document may make: a measured PD Gazebo result.
FORBIDDEN = [
    "PD Gazebo-measured",
    "PD measured result:",
    "new simulation was run",
]


def check(inventory, metrics):
    errors = []
    for anchor in INVENTORY_ANCHORS:
        if anchor not in inventory:
            errors.append(f"inventory anchor missing {anchor!r}")
    for anchor in METRICS_ANCHORS:
        if anchor not in metrics:
            errors.append(f"metrics anchor missing {anchor!r}")
    for text, name in ((inventory, "inventory"), (metrics, "metrics")):
        if text.count("not-measured") < 5:
            errors.append(f"{name} not-measured count "
                          f"{text.count('not-measured')}")
        for phrase in FORBIDDEN:
            if phrase in text:
                errors.append(f"{name} forbidden claim {phrase!r}")
    return errors


class TestInventoryMetricsLabellingContract(unittest.TestCase):
    def setUp(self):
        self.inventory = INVENTORY.read_text()
        self.metrics = METRICS.read_text()

    def test_contract(self):
        self.assertEqual(check(self.inventory, self.metrics), [])

    def test_mutations_fail(self):
        self.assertTrue(check(
            self.inventory.replace("no invented numbers",
                                   "invented numbers"),
            self.metrics))
        self.assertTrue(check(
            self.inventory,
            self.metrics.replace("NOT Gazebo-measured",
                                 "Gazebo-measured")))
        self.assertTrue(check(
            self.inventory.replace("not-measured", "measured"),
            self.metrics))


if __name__ == "__main__":
    unittest.main()
