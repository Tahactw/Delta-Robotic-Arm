"""main.py imports vs scripts module inventory pin (#977, Agent 1).

Static only: AST-parse gazebo-dynamic/scripts/main.py and list the
gazebo-dynamic/scripts/ directory; never import or execute main.py.
Pins current agreement/divergence exactly; harmonizes nothing.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "gazebo-dynamic" / "scripts"

EXPECTED_MODULES = [
    "analyze_results", "closure_report", "config_check", "control",
    "docs_path_check", "forearm_spin_audit", "gen_world",
    "hw_interface_check", "kinematics", "log_triage", "main",
    "make_assets", "metrics_report", "pid_compare", "pid_pd_metrics",
    "preflight", "ros2_verify", "run_manifest", "scenario",
    "score_run", "seed_gate", "smoothness_report", "spin_check",
    "spin_decay", "suction_audit", "suction_seal",
    "suction_tightness", "sweep", "torque_report", "validate_world",
    "vision",
]
LOCAL_IMPORTS = {"kinematics", "control", "scenario", "vision"}


class MainImportsInventoryParityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tree = ast.parse(
            (SCRIPTS / "main.py").read_text(encoding="utf-8"))
        cls.modules = sorted(p.stem for p in SCRIPTS.glob("*.py"))

    def _imports(self):
        plain, froms = [], []
        for node in self.tree.body:
            if isinstance(node, ast.Import):
                plain += [(a.name, a.asname) for a in node.names]
            elif isinstance(node, ast.ImportFrom):
                froms.append((node.module,
                              [(a.name, a.asname) for a in node.names]))
        return plain, froms

    def test_scripts_module_inventory(self):
        self.assertEqual(self.modules, EXPECTED_MODULES)
        self.assertEqual(len(self.modules), 31)

    def test_local_imports_exist_in_inventory(self):
        plain, froms = self._imports()
        imported = {name for name, _ in plain} | {m for m, _ in froms}
        # Exactly four sibling modules are imported, and every one
        # of them exists in the scripts directory.
        self.assertEqual(imported & set(self.modules), LOCAL_IMPORTS)
        self.assertTrue(LOCAL_IMPORTS <= set(self.modules))
        # The other 26 sibling modules (plus main itself) are not
        # imported by main.py.
        self.assertEqual(
            set(self.modules) - LOCAL_IMPORTS - {"main"},
            set(EXPECTED_MODULES) - LOCAL_IMPORTS - {"main"})
        self.assertEqual(
            len(set(self.modules) - LOCAL_IMPORTS - {"main"}), 26)

    def test_local_imported_names(self):
        _, froms = self._imports()
        by_module = dict(froms)
        self.assertEqual(by_module["kinematics"], [("ik", None)])
        self.assertEqual(by_module["control"],
                         [("PathSegment", None),
                          ("move_duration", None),
                          ("ActuatorModel", None)])
        self.assertEqual(by_module["vision"],
                         [("detect", "_detect"),
                          ("detect_timed", None), ("Tracker", None),
                          ("RunMetrics", None),
                          ("select_target", None),
                          ("HSV_RANGES", None),
                          ("apply_camera_realism", None)])
        plain, _ = self._imports()
        self.assertIn(("scenario", "sc_mod"), plain)

    def test_external_imports_not_in_inventory(self):
        plain, froms = self._imports()
        external = {name.split(".")[0] for name, _ in plain} | {
            m.split(".")[0] for m, _ in froms}
        self.assertEqual(external - LOCAL_IMPORTS,
                         {"os", "sys", "time", "json", "argparse",
                          "numpy", "cv2", "gz"})
        self.assertEqual((external - LOCAL_IMPORTS)
                         & set(self.modules), set())


if __name__ == "__main__":
    unittest.main()
