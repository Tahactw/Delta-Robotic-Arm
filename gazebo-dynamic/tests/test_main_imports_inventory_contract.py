"""Static contract: main.py imports vs scripts inventory (#977). No exec."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "gazebo-dynamic" / "scripts"
LOCAL = {"kinematics", "control", "scenario", "vision"}
INVENTORY = {"analyze_results", "closure_report", "config_check", "control",
             "docs_path_check", "forearm_spin_audit", "gen_world",
             "hw_interface_check", "kinematics", "log_triage", "main",
             "make_assets", "metrics_report", "pid_compare", "pid_pd_metrics",
             "preflight", "ros2_verify", "run_manifest", "scenario",
             "score_run", "seed_gate", "smoothness_report", "spin_check",
             "spin_decay", "suction_audit", "suction_seal",
             "suction_tightness", "sweep", "torque_report", "validate_world",
             "vision"}


def check(main_text, inventory):
    errors = []
    tree = ast.parse(main_text)
    imported = set()
    for node in tree.body:
        if isinstance(node, ast.Import):
            imported |= {a.name.split(".")[0] for a in node.names}
        elif isinstance(node, ast.ImportFrom) and node.module:
            imported.add(node.module.split(".")[0])
    if imported & inventory != LOCAL:
        errors.append(f"local imports {sorted(imported & inventory)}")
    if not LOCAL <= inventory:
        errors.append("local import missing from scripts inventory")
    if inventory != INVENTORY:
        errors.append(f"inventory drift {sorted(inventory ^ INVENTORY)}")
    return errors


class TestMainImportsInventoryContract(unittest.TestCase):
    def setUp(self):
        self.text = (SCRIPTS / "main.py").read_text()
        self.inventory = {p.stem for p in SCRIPTS.glob("*.py")}

    def test_contract(self):
        self.assertEqual(check(self.text, self.inventory), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.text.replace("from kinematics import ik",
                                                "from missing import ik"),
                              self.inventory))
        self.assertTrue(check(self.text, self.inventory | {"extra"}))


if __name__ == "__main__":
    unittest.main()
