"""Exact static contract for ros2 controllers.yaml (#655).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Static text only, no simulation.
"""
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "ros2" / "delta_description" / "config" / "controllers.yaml"


class TestRos2ControllersYamlExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.lines = cls.data.decode("utf-8").splitlines()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 1014)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "a6d5d69f1f8ebd518c591ada24e0888212585fedf6815145d557a1cdde0a7d22")

    def test_structured_pins(self):
        self.assertEqual(len(self.lines), 26)
        self.assertEqual(
            self.lines[0],
            "# Shared sim/real controller config (#85): the same file loads in")
        top = [ln for ln in self.lines
               if ln in ("controller_manager:", "delta_controller:")]
        self.assertEqual(top, ["controller_manager:", "delta_controller:"])
        stripped = [ln.strip() for ln in self.lines]
        for token in ("joints: [motor0, motor1, motor2]",
                      "command_interfaces: [position]",
                      "state_interfaces: [position, velocity]"):
            self.assertIn(token, stripped)
        self.assertEqual(
            self.lines[-1],
            "      motor2: {trajectory: 0.05, goal: 0.02}")


if __name__ == "__main__":
    unittest.main()
