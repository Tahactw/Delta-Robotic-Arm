"""Static parity: seed_gate.py default argument values vs RUNBOOK.md (#1317).

Stdlib only; AST/text parsing, target code never imported or executed.
RUNBOOK is Arabic; anchors below are its numeric/code literals.
Divergences pinned as-is.
"""
import ast, os, pathlib, unittest
ROOT = os.path.join(os.path.dirname(__file__), "..")
SRC = os.path.join(ROOT, "scripts", "seed_gate.py")
DOC = os.path.join(ROOT, "RUNBOOK.md")

def parse(path):
    text = pathlib.Path(path).read_text(encoding="utf-8")
    tree = ast.parse(text); consts, args = {}, {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                and isinstance(node.targets[0], ast.Name):
            try: consts[node.targets[0].id] = ast.literal_eval(node.value)
            except (ValueError, SyntaxError): pass
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                and node.func.attr == "add_argument" and node.args
                and isinstance(node.args[0], ast.Constant)):
            kw = {}
            for k in node.keywords:
                try: kw[k.arg] = ast.literal_eval(k.value)
                except (ValueError, SyntaxError): kw[k.arg] = ast.get_source_segment(text, k.value)
            args[node.args[0].value] = kw
    return consts, args, text

class TestSeedGateDefaultsRunbookParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.consts, cls.args, cls.src = parse(SRC)
        cls.doc = pathlib.Path(DOC).read_text(encoding="utf-8")

    def test_default_constants_exact(self):
        self.assertEqual(self.consts["DEFAULT_SEEDS"], (7, 42))
        self.assertEqual(self.consts["DEFAULT_CAP"], 1.40)
        self.assertEqual(self.consts["DEFAULT_MIN_PICK_SUCCESS_PCT"], 100.0)
        self.assertEqual(self.consts["DEFAULT_MAX_CLOSURE_MEAN_MM"], 0.5)
        self.assertEqual(self.consts["DEFAULT_MAX_CLOSURE_MAX_MM"], 5.0)
        self.assertEqual(self.consts["DEFAULT_MAX_SATURATION_PCT"], 5.0)

    def test_parser_defaults_reference_constants(self):
        self.assertEqual(list(self.args), ["results_dir", "--seeds", "--json",
            "--self-test", "--cap", "--min-pick-success-pct",
            "--max-closure-mean-mm", "--max-closure-max-mm", "--max-saturation-pct"])
        self.assertEqual(self.args["results_dir"].get("nargs"), "?")
        self.assertNotIn("default", self.args["results_dir"])  # implicit None
        self.assertEqual(self.args["--seeds"]["default"],
                         '",".join(str(s) for s in DEFAULT_SEEDS)')
        for flag in ("--json", "--self-test"):
            self.assertEqual(self.args[flag].get("action"), "store_true", flag)
            self.assertNotIn("default", self.args[flag], flag)
        self.assertEqual(self.args["--cap"]["default"], "DEFAULT_CAP")
        self.assertEqual(self.args["--min-pick-success-pct"]["default"],
                         "DEFAULT_MIN_PICK_SUCCESS_PCT")
        self.assertEqual(self.args["--max-closure-mean-mm"]["default"],
                         "DEFAULT_MAX_CLOSURE_MEAN_MM")
        self.assertEqual(self.args["--max-closure-max-mm"]["default"],
                         "DEFAULT_MAX_CLOSURE_MAX_MM")
        self.assertEqual(self.args["--max-saturation-pct"]["default"],
                         "DEFAULT_MAX_SATURATION_PCT")
        # help text repeats the numeric defaults
        for anchor in ("(default 7,42)", "(default 1.40)", "(default 100)",
                       "(default 0.5)", "(default 5.0)"):
            self.assertIn(anchor, self.src)

    def test_runbook_seed_and_cap_anchors_match(self):
        self.assertIn("SEED=7, CUBES=6, BELT=0.10", self.doc)
        self.assertIn("results/run_result_seed7.json", self.doc)
        self.assertIn("results/run_result_seed42.json", self.doc)
        self.assertEqual(self.consts["DEFAULT_SEEDS"], (7, 42))
        self.assertIn("1.40 N·m", self.doc)
        self.assertEqual(self.consts["DEFAULT_CAP"], 1.40)

    def test_threshold_defaults_are_headroom_over_runbook_reference(self):
        # RUNBOOK reference: 6/6 both seeds, closure mean ~0.28 / max ~2.9,
        # saturation ~1% (Arabic text, numeric literals pinned)
        self.assertIn("6/6 verified", self.doc)
        self.assertIn("0.28", self.doc); self.assertIn("2.9", self.doc)
        self.assertEqual(self.consts["DEFAULT_MIN_PICK_SUCCESS_PCT"], 100.0)  # 6/6
        self.assertGreater(self.consts["DEFAULT_MAX_CLOSURE_MEAN_MM"], 0.28)
        self.assertGreater(self.consts["DEFAULT_MAX_CLOSURE_MAX_MM"], 2.9)
        self.assertGreater(self.consts["DEFAULT_MAX_SATURATION_PCT"], 1.0)

    def test_thresholds_and_script_have_no_runbook_anchor(self):
        self.assertNotIn("seed_gate", self.doc)
        for flag in ("--seeds", "--cap", "--min-pick-success-pct",
                     "--max-closure-mean-mm", "--max-closure-max-mm",
                     "--max-saturation-pct", "--json", "--self-test"):
            self.assertNotIn(flag, self.doc, flag)
        # RUNBOOK documents run.sh defaults instead (divergence pinned)
        self.assertIn("`SEED`", self.doc); self.assertIn("`CUBES`", self.doc)
        self.assertIn("`BELT`", self.doc)

if __name__ == "__main__":
    unittest.main()
