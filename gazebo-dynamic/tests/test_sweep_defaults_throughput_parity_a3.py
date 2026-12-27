"""Static parity: sweep.py default argument values vs THROUGHPUT.md (#1316).

Stdlib only; AST/text parsing, target code never imported or executed.
Divergences pinned as-is. Measured anchors are Dash's gate record in
the doc, not re-measured here.
"""
import ast, os, pathlib, re, unittest
ROOT = os.path.join(os.path.dirname(__file__), "..")
SRC = os.path.join(ROOT, "scripts", "sweep.py")
DOC = os.path.join(ROOT, "THROUGHPUT.md")

def arguments(path):
    text = pathlib.Path(path).read_text(encoding="utf-8")
    tree = ast.parse(text); out = {}
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                and node.func.attr == "add_argument" and node.args
                and isinstance(node.args[0], ast.Constant)):
            kw = {}
            for k in node.keywords:
                try: kw[k.arg] = ast.literal_eval(k.value)
                except (ValueError, SyntaxError): kw[k.arg] = ast.get_source_segment(text, k.value)
            out[node.args[0].value] = kw
    return out, text

class TestSweepDefaultsThroughputParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.args, cls.src = arguments(SRC)
        cls.doc = pathlib.Path(DOC).read_text(encoding="utf-8")

    def test_exact_argument_set_and_store_true_defaults(self):
        self.assertEqual(list(self.args), ["--analytic", "--gazebo", "--quick",
            "--force", "--gap", "--colors", "--seed", "--cubes", "--timeout", "--out"])
        for flag in ("--analytic", "--gazebo", "--quick", "--force"):
            # store_true: implicit default False, no explicit default kwarg
            self.assertEqual(self.args[flag].get("action"), "store_true", flag)
            self.assertNotIn("default", self.args[flag], flag)

    def test_value_defaults_exact(self):
        self.assertEqual(self.args["--gap"], {"type": "float", "default": 11.0})
        self.assertEqual(self.args["--colors"],
                         {"type": "int", "default": 4, "choices": (3, 4)})
        self.assertEqual(self.args["--seed"], {"type": "int", "default": 7})
        self.assertEqual(self.args["--cubes"], {"type": "int", "default": 12})
        self.assertEqual(self.args["--timeout"], {"type": "int", "default": 1500})
        self.assertEqual(self.args["--out"], {"default": None})

    def test_doc_validated_scene_defaults_vs_cli(self):
        self.assertIn("seed 7/42, 6 cubes, 100 mm/s, 50 g, 40 mm, 3 colours", self.doc)
        # --seed default is the first validated seed; 42 is not a CLI default
        self.assertEqual(self.args["--seed"]["default"], 7)
        # Divergences pinned: CLI defaults are the sweep point, not the
        # validated default scene (12 vs 6 cubes, 4 vs 3 colours)
        self.assertNotEqual(self.args["--cubes"]["default"], 6)
        self.assertNotEqual(self.args["--colors"]["default"], 3)
        self.assertIn(3, self.args["--colors"]["choices"])

    def test_doc_verified_point_matches_gap_cubes_defaults(self):
        self.assertIn("arrival gap 11.0 s, 12 cubes, 3 colours", self.doc)
        self.assertIn("12/12 verified", self.doc)
        self.assertIn("cycle 10.36 s/cube", self.doc)
        self.assertEqual(self.args["--gap"]["default"], 11.0)
        self.assertEqual(self.args["--cubes"]["default"], 12)
        # colours still diverge at the verified point (4 CLI vs 3 doc)
        self.assertEqual(self.args["--colors"]["default"], 4)

    def test_timeout_and_out_have_no_doc_anchor(self):
        self.assertNotIn("1500", self.doc)
        self.assertNotIn("--timeout", self.doc)
        self.assertNotIn("--out", self.doc)
        # --out=None fallback names in code; only analytic one is in doc
        self.assertIn('"analytic_matrix.csv" if args.analytic else "sweep.csv"', self.src)
        self.assertIn("results/analytic_matrix.csv", self.doc)
        self.assertNotIn("sweep.csv", self.doc)
        self.assertIn("python3 scripts/sweep.py --gazebo          # 100/150/200 x 50..500 g, gap 11.0", self.doc)

if __name__ == "__main__":
    unittest.main()
