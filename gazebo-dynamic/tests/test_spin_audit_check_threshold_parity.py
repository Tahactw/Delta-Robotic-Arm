"""forearm_spin_audit.py vs spin_check.py thresholds parity (#1020).

Static only: AST/text, neither target imported/executed. Divergence
pinned: only spin_check carries PROPOSED spin thresholds.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
AUDIT = GD / "scripts" / "forearm_spin_audit.py"
CHECK = GD / "scripts" / "spin_check.py"


def constants(path):
    tree = ast.parse(path.read_text(encoding="utf-8"))
    consts = {}
    for n in tree.body:
        if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name):
            try:
                consts[n.targets[0].id] = ast.literal_eval(n.value)
            except (ValueError, SyntaxError):
                pass
    return tree, consts


class SpinAuditCheckParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.audit_tree, cls.audit = constants(AUDIT)
        cls.check_tree, cls.check = constants(CHECK)

    def test_spin_check_proposed_thresholds(self):
        self.assertEqual(self.check["PROPOSED"],
                         {"tau_fit_s": (0.05, 0.2), "episode_max_s": 1.0,
                          "peak_rad_s": 20.0,
                          "residual_rms_rad_s": 0.1})
        self.assertEqual(len(self.check["EXPECTED_HEADER"]), 32)

    def test_audit_has_no_proposed_thresholds(self):
        self.assertNotIn("PROPOSED", self.audit)
        self.assertEqual(self.audit["TORQUE_CAP"], 1.40)
        audit_text = AUDIT.read_text(encoding="utf-8")
        self.assertIn("EXPECTED_RODS = [f\"rod{i}_{j}\" "
                      "for i in range(3) for j in range(2)]", audit_text)

    def test_exit_semantics_divergence(self):
        audit_doc = re.sub(r"\s+", " ", ast.get_docstring(self.audit_tree) or "")
        check_doc = re.sub(r"\s+", " ", ast.get_docstring(self.check_tree) or "")
        self.assertIn("1 = topology differs", audit_doc)
        self.assertIn("exit 1 = documented STOP", check_doc)
        self.assertIn("they never change the exit code", check_doc)


if __name__ == "__main__":
    unittest.main()
