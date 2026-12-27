"""suction_audit.py constants vs SUCTION_TIGHTNESS.md anchors pin
(#1080, Agent 1).

Static only: AST-parse gazebo-dynamic/scripts/suction_audit.py and
read gazebo-dynamic/SUCTION_TIGHTNESS.md as text; never import or
execute suction_audit.py. Pin only; harmonizes nothing.

Agreement pinned: engage threshold 0.028 m = MD "serr < 28 mm",
force cap 8.0 N = MD "sقف 8 N", spring k 180.0 = MD "180·err".
Divergence pinned: the MD also anchors damping 10, alignment
torque cap 0.06 N·m and 50 g gravity compensation, none of which
has a named constant in suction_audit.py.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
AUDIT_PY = ROOT / "gazebo-dynamic" / "scripts" / "suction_audit.py"
TIGHTNESS_MD = ROOT / "gazebo-dynamic" / "SUCTION_TIGHTNESS.md"


def _module_constants(tree):
    out = {}
    for node in tree.body:
        if (isinstance(node, ast.Assign) and len(node.targets) == 1
                and isinstance(node.targets[0], ast.Name)):
            try:
                out[node.targets[0].id] = ast.literal_eval(node.value)
            except (ValueError, SyntaxError):
                out[node.targets[0].id] = ast.unparse(node.value)
    return out


class SuctionAuditConstantsVsTightnessMdParityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.audit_src = AUDIT_PY.read_text(encoding="utf-8")
        cls.md = TIGHTNESS_MD.read_text(encoding="utf-8")
        cls.consts = _module_constants(ast.parse(cls.audit_src))

    def test_module_constants_exact(self):
        self.assertEqual(self.consts, {
            "DEFAULT_ENGAGE_M": 0.028,
            "DEFAULT_CAP_N": 8.0,
            "DEFAULT_SPRING_K": 180.0,
            "SEED_RE": "re.compile('seed[_-]?(\\\\d+)', re.IGNORECASE)",
            "TIME_COLUMNS": ("t", "time", "timestamp"),
            "SUCTION_COLUMNS": ("suction",),
            "SERR_COLUMNS": ("serr", "suction_err", "suction_error"),
        })

    def test_engage_threshold_agrees_with_md_28mm(self):
        self.assertEqual(self.consts["DEFAULT_ENGAGE_M"] * 1000, 28.0)
        self.assertIn("`serr < 28 mm`", self.md)
        self.assertIn("عتبة 28 مم", self.md)

    def test_cap_and_spring_agree_with_md_anchors(self):
        self.assertEqual(self.consts["DEFAULT_CAP_N"], 8.0)
        self.assertIn("سقف 8 N", self.md)
        self.assertEqual(self.consts["DEFAULT_SPRING_K"], 180.0)
        self.assertIn("`180·err − 10·vel`", self.md)
        self.assertIn("`180·serr`", self.md)

    def test_md_only_anchors_have_no_audit_constant(self):
        # Damping 10, alignment cap 0.06 N·m, 50 g compensation are
        # MD/plugin anchors with no named constant in the audit.
        self.assertIn("0.06 N·m", self.md)
        self.assertIn("50 g", self.md)
        for name in self.consts:
            self.assertNotRegex(name, r"DAMP|ALIGN|GRAV|MASS|TORQUE")
        self.assertNotIn("0.06", self.audit_src)

    def test_seed_and_column_names_match_md_vocabulary(self):
        # MD evidence is per seed 7/42 over serr/suction episodes;
        # the audit's column pins carry exactly those names.
        self.assertIn("seed 7", self.md)
        self.assertIn("42", self.md)
        self.assertIn("serr", self.consts["SERR_COLUMNS"])
        self.assertIn("suction", self.consts["SUCTION_COLUMNS"])
        self.assertTrue(re.search(r"seed\[_-\]\?", self.audit_src))


if __name__ == "__main__":
    unittest.main()
