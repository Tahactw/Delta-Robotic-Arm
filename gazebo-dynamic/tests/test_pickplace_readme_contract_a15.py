"""Static contract for pickplace/README.md (#406). Text only, no sim."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
README = ROOT / "pickplace" / "README.md"
LITERALS = [
    "How to run it yourself (Ubuntu 24.04)",
    "Install Gazebo Harmonic",
    "./run.sh",
    "SEED=42 ./run.sh",
    "CUBES=9 ./run.sh",
    "BELT_SPEED=0.08 ./run.sh  # faster belt, m/s (default 0.05 = 50 mm/s)",
    "0.03-0.08 m/s is the tested range.",
    "Seed 7, 6 cubes (2 red, 2 green, 2 blue, 32 mm)",
    "belt speed 50 mm/s constant",
    "6/6 sorted",
    "Physics — honest split",
    "Full DART physics (dynamic):** cubes",
    "Still a force model,\nnot a rigid weld: the cube remains dynamic and drops on release.",
    "**Kinematic:** robot links.",
    "link poses are set from exact inverse kinematics",
    "Suction wobble fix (2026-12-22)",
    "Mesh quality (faceted/\"high-poly\" fix, 2026-12-22)",
    "Per-run quality is measured, not assumed:",
    "Report those numbers from the actual\nrun; a synthetic-frame result is not a simulator result.",
]
FORBIDDEN = ["seed 7/42 gate", "seed7/42 gate", "current performance",
             "links are dynamic", "rigid weld holds"]


def errors(text):
    errs = [f"literal missing: {lit}" for lit in LITERALS if lit not in text]
    errs += [f"bound upgraded: {lit}" for lit in FORBIDDEN
             if lit in text.lower()]
    return errs


class PickplaceReadmeContract(unittest.TestCase):
    def setUp(self):
        self.text = README.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(errors(self.text.replace(
            "**Kinematic:** robot links.", "**Dynamic:** robot links.")))
        self.assertTrue(errors(self.text.replace(
            "a synthetic-frame result is not a simulator result.",
            "a synthetic-frame result is a simulator result.")))
        self.assertTrue(errors(self.text.replace(
            "default 0.05 = 50 mm/s", "default 0.10 = 100 mm/s")))
        self.assertTrue(errors(self.text.replace(
            "not a rigid weld", "a rigid weld holds")))


if __name__ == "__main__":
    unittest.main()
