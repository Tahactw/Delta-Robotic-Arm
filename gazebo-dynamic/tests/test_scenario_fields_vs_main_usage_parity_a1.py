"""scenario.py fields vs main.py scenario usage pin (#1049, Agent 1).

Static only: AST-parse gazebo-dynamic/scripts/scenario.py and
gazebo-dynamic/scripts/main.py; never import or execute either.
Pins current agreement/divergence exactly; harmonizes nothing.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "gazebo-dynamic" / "scripts"


def _tree(name):
    return ast.parse((SCRIPTS / name).read_text(encoding="utf-8"))


def _scenario_class(tree):
    for node in tree.body:
        if isinstance(node, ast.ClassDef) and node.name == "Scenario":
            return node
    raise AssertionError("Scenario class not found")


class ScenarioFieldsVsMainUsageParityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.scenario = _tree("scenario.py")
        cls.main = _tree("main.py")
        cls.cls = _scenario_class(cls.scenario)

    def _fields(self):
        """self.<field> assignments in Scenario.__init__, in order."""
        out = []
        for node in self.cls.body:
            if isinstance(node, ast.FunctionDef) and node.name == "__init__":
                for sub in ast.walk(node):
                    if isinstance(sub, ast.Assign):
                        for target in sub.targets:
                            if (isinstance(target, ast.Attribute)
                                    and isinstance(target.value, ast.Name)
                                    and target.value.id == "self"):
                                out.append(target.attr)
        return out

    def _methods(self):
        return {n.name: n for n in self.cls.body
                if isinstance(n, ast.FunctionDef)}

    def _main_attrs(self, base):
        return {n.attr for n in ast.walk(self.main)
                if isinstance(n, ast.Attribute)
                and isinstance(n.value, ast.Name) and n.value.id == base}

    def test_scenario_field_inventory(self):
        self.assertEqual(self._fields(), [
            "seed", "cubes", "belt_speed", "n_colors", "mass_kg",
            "size_m", "mixed_sizes", "arrival_gap_s", "spacing_jitter",
            "speed_scale",
        ])

    def test_scenario_method_inventory_and_colors_property(self):
        methods = self._methods()
        self.assertEqual(sorted(methods), [
            "__init__", "belt_center_x",
            "belt_length", "box_centers", "box_width", "colors",
            "cube_inertia", "cube_size", "cycle_s", "env", "manifest",
            "max_sim_time", "payload_torque_increment_nm", "slot_points",
            "stream", "suction_force_cap_n", "validate", "verified_z_max",
        ])
        # colors is the only property; the rest are plain methods.
        props = [name for name, node in methods.items()
                 if any(isinstance(d, ast.Name) and d.id == "property"
                        for d in node.decorator_list)]
        self.assertEqual(props, ["colors"])

    def test_main_scenario_wiring(self):
        imports = [ast.unparse(n) for n in self.main.body
                   if isinstance(n, (ast.Import, ast.ImportFrom))]
        self.assertIn("import scenario as sc_mod", imports)
        assigns = [ast.unparse(n) for n in ast.walk(self.main)
                   if isinstance(n, ast.Assign)
                   and "sc_mod.Scenario" in ast.unparse(n.value)]
        self.assertEqual(assigns, ["SC = sc_mod.Scenario(_env)"])
        self.assertEqual(self._main_attrs("sc_mod"),
                         {"PLACE_Z", "SLOT_XY", "Scenario"})

    def test_main_sc_usage_resolves_to_scenario_members(self):
        used = self._main_attrs("SC")
        self.assertEqual(used, {
            "belt_speed", "box_centers", "colors", "cubes", "mass_kg",
            "max_sim_time", "n_colors", "seed", "size_m", "slot_points",
            "speed_scale", "verified_z_max",
        })
        members = set(self._fields()) | set(self._methods())
        self.assertEqual(used - members, set())

    def test_unused_fields_and_methods_pinned(self):
        # Defined on Scenario but never touched via SC in main.py:
        # three fields and the analytic/manifest/stream helpers.
        used = self._main_attrs("SC")
        self.assertEqual(set(self._fields()) - used,
                         {"mixed_sizes", "arrival_gap_s", "spacing_jitter"})
        self.assertEqual(set(self._methods()) - used, {
            "__init__", "validate", "box_width", "cube_size",
            "cube_inertia", "stream", "belt_length", "belt_center_x",
            "cycle_s", "suction_force_cap_n",
            "payload_torque_increment_nm", "manifest", "env",
        })

    def test_module_constants_main_reads(self):
        consts = {}
        for node in self.scenario.body:
            if (isinstance(node, ast.Assign) and len(node.targets) == 1
                    and isinstance(node.targets[0], ast.Name)
                    and node.targets[0].id in ("PLACE_Z", "SLOT_XY")):
                consts[node.targets[0].id] = ast.literal_eval(node.value)
        self.assertEqual(consts, {
            "PLACE_Z": 0.36,
            "SLOT_XY": [(-0.018, -0.005), (0.016, 0.012)],
        })


if __name__ == "__main__":
    unittest.main()
