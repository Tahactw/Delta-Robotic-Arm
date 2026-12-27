"""control.py environment-variable names vs run.sh exports pin (#1079, Agent 1).

Static only: read gazebo-dynamic/scripts/control.py and
gazebo-dynamic/run.sh as text; never import or execute either.
Pins current divergence exactly; harmonizes nothing.

Divergence pinned: run.sh exports five variables (for Gazebo/Xvfb),
while control.py reads no environment variables at all -- it imports
only math/dataclasses, and run.sh passes SEED/CUBES/BELT to main.py
as CLI flags, not through the environment.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CONTROL_PY = ROOT / "gazebo-dynamic" / "scripts" / "control.py"
RUN_SH = ROOT / "gazebo-dynamic" / "run.sh"

EXPECTED_EXPORTS = [
    "LIBGL_ALWAYS_SOFTWARE",
    "GZ_SIM_PHYSICS_ENGINE_PATH",
    "GZ_RENDERING_PLUGIN_PATH",
    "GZ_SIM_SYSTEM_PLUGIN_PATH",
    "DISPLAY",
]
# Assigned in run.sh but NOT exported; SEED/CUBES/BELT reach the
# simulation as CLI flags on the main.py/gen_world.py lines.
EXPECTED_UNEXPORTED = ["SEED", "CUBES", "BELT", "PLUG"]


class ControlEnvVsRunShExportsParityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.control = CONTROL_PY.read_text(encoding="utf-8")
        cls.run_sh = RUN_SH.read_text(encoding="utf-8")

    def test_run_sh_exported_variables_exact(self):
        exports = re.findall(
            r"^\s*export\s+([A-Z_][A-Z0-9_]*)=", self.run_sh, re.MULTILINE)
        self.assertEqual(exports, EXPECTED_EXPORTS)

    def test_run_sh_unexported_assignments_exact(self):
        assigns = re.findall(
            r"(?:^|;\s*)([A-Z_][A-Z0-9_]*)\s*=", self.run_sh, re.MULTILINE)
        self.assertEqual(assigns, EXPECTED_UNEXPORTED)
        for name in EXPECTED_UNEXPORTED:
            self.assertNotIn(f"export {name}", self.run_sh)

    def test_control_py_reads_no_environment(self):
        # No os import, no environ/getenv anywhere in control.py.
        self.assertNotIn("environ", self.control)
        self.assertNotIn("getenv", self.control)
        self.assertNotRegex(self.control, r"(?m)^import os\b")
        self.assertNotRegex(self.control, r"(?m)^from os\b")
        imports = re.findall(
            r"(?m)^(?:import|from)\s+([\w.]+)", self.control)
        self.assertEqual(imports, ["math", "dataclasses"])

    def test_no_exported_name_is_consumed_by_control_py(self):
        # The full divergence: none of run.sh's exported (or
        # unexported) names appears in control.py at all.
        for name in EXPECTED_EXPORTS + EXPECTED_UNEXPORTED:
            self.assertNotIn(name, self.control)

    def test_seed_cubes_belt_passed_as_cli_flags(self):
        self.assertIn(
            'python3 scripts/main.py --seed "$SEED" --cubes "$CUBES" '
            '--belt "$BELT"', self.run_sh)
        self.assertIn(
            'python3 scripts/gen_world.py --seed "$SEED" '
            '--cubes "$CUBES"', self.run_sh)


if __name__ == "__main__":
    unittest.main()
