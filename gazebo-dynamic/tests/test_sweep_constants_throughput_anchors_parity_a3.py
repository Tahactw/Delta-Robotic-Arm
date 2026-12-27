"""Parity: sweep.py constant names vs THROUGHPUT.md sweep anchors (#1232).

Stdlib only; AST/text parse, target code never imported/executed.
Constant names are code-only; the doc carries value anchors instead --
pinned as divergence. Analytic grid vs measured anchors kept separate.
"""
import ast, os, unittest
ROOT = os.path.join(os.path.dirname(__file__), "..")
SRC = os.path.join(ROOT, "scripts", "sweep.py")
DOC = os.path.join(ROOT, "THROUGHPUT.md")
CONSTANTS = {"ROOT": None, "BELTS": (0.100, 0.150, 0.200),
             "MASSES_G": (50, 200, 350, 500), "GAPS": (4.6, 7.57, 9.0, 11.0)}
# constant -> exact doc anchor phrase carrying its values (names absent)
DOC_ANCHORS = {
 "BELTS": "belt 100/150/200 mm/s",
 "MASSES_G": "mass 50/200/350/500 g",
 "GAPS": "arrival gap 4.6/7.57/9.0/11.0 s",
}
CLI_DEFAULTS = {"--gap": 11.0, "--colors": 4, "--seed": 7,
                "--cubes": 12, "--timeout": 1500}

def module_assigns(tree):
    out = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                and isinstance(node.targets[0], ast.Name):
            try:
                out[node.targets[0].id] = ast.literal_eval(node.value)
            except (ValueError, SyntaxError):
                out[node.targets[0].id] = None
    return out

class TestSweepConstantsThroughputParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src = open(SRC, encoding="utf-8").read()
        cls.doc = open(DOC, encoding="utf-8").read()
        cls.tree = ast.parse(cls.src)
        cls.assigns = module_assigns(cls.tree)

    def test_constant_names_and_values_exact(self):
        self.assertEqual(self.assigns, CONSTANTS)
        # grid size is the doc's 48-point analytic anchor
        self.assertEqual(len(CONSTANTS["BELTS"]) * len(CONSTANTS["MASSES_G"])
                         * len(CONSTANTS["GAPS"]), 48)
        self.assertIn("48 points", self.doc)
        self.assertIn("12/48", self.doc)

    def test_constant_names_absent_from_doc_values_present(self):
        for name, phrase in DOC_ANCHORS.items():
            self.assertNotIn(name, self.doc, name)  # pinned divergence
            self.assertIn(phrase, self.doc, name)
        self.assertNotIn("ROOT", self.doc)
        # doc expansion knobs are env names, not sweep constants
        for knob in ("CUBES", "BELT_SPEED", "ARRIVAL_GAP_S", "CUBE_MASS_G"):
            self.assertIn(knob, self.doc)
            self.assertNotIn(knob, self.assigns)

    def test_belts_unit_conversion_anchor(self):
        # code stores m/s, doc anchors mm/s: exact x1000 parity
        self.assertEqual([b * 1000 for b in CONSTANTS["BELTS"]],
                         [100.0, 150.0, 200.0])
        self.assertIn("100 mm/s belt, 50 g", self.doc)
        self.assertIn("arrival gap 11.0 s, 12 cubes, 3 colours", self.doc)

    def test_cli_defaults_vs_doc_anchors(self):
        defaults = {}
        for node in ast.walk(self.tree):
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) \
                    and node.func.attr == "add_argument" and node.args \
                    and isinstance(node.args[0], ast.Constant):
                for kw in node.keywords:
                    if kw.arg == "default":
                        try:
                            defaults[node.args[0].value] = ast.literal_eval(kw.value)
                        except (ValueError, SyntaxError):
                            pass
        for flag, value in CLI_DEFAULTS.items():
            self.assertEqual(defaults.get(flag), value, flag)
        # pinned divergence: --colors default 4 vs doc verified 3 colours
        self.assertIn("3 colours", self.doc)
        self.assertIn("4 colours", self.doc)

    def test_measured_anchors_doc_only_not_constants(self):
        for phrase in ("MEASURED-VERIFIED 12/12", "cycle 10.36 s/cube",
                       "saturation 0.79%", "13.0 cubes/min claim are withdrawn",
                       "measured cycle 7.57 s/cube", "cycle 8.73 s/cube"):
            self.assertIn(phrase, self.doc)
        # measured anchors never appear as sweep.py constant values/names
        for name in ("MEASURED_CYCLE_S", "VERIFIED", "SATURATION"):
            self.assertNotIn(name, self.assigns)
        # GAPS keeps measured-failed points, labelled in code comment
        self.assertIn("4.6/9.0 = measured-failed points", self.src)
        self.assertIn("analytic_model_not_gazebo", self.src)
if __name__ == "__main__":
    unittest.main()
