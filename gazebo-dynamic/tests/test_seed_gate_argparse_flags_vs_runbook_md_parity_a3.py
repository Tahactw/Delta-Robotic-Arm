"""Static parity: seed_gate.py argparse flags vs RUNBOOK.md flag anchors (#1290).

Stdlib only; parses seed_gate.py as AST and RUNBOOK.md as text. Target code
is never imported or executed. Divergence is pinned exactly as-is.
"""
import ast
import os
import pathlib
import re
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..")
SCRIPT = os.path.join(ROOT, "scripts", "seed_gate.py")
DOC = os.path.join(ROOT, "RUNBOOK.md")


def parse_script(path):
    text = pathlib.Path(path).read_text(encoding="utf-8")
    tree = ast.parse(text)
    calls, consts = [], {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1:
            target = node.targets[0]
            if isinstance(target, ast.Name):
                try:
                    consts[target.id] = ast.literal_eval(node.value)
                except (ValueError, SyntaxError):
                    pass
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and node.func.attr == "add_argument"
                and node.args
                and isinstance(node.args[0], ast.Constant)
                and isinstance(node.args[0].value, str)):
            kwargs = {}
            for kw in node.keywords:
                try:
                    kwargs[kw.arg] = ast.literal_eval(kw.value)
                except (ValueError, SyntaxError):
                    kwargs[kw.arg] = ast.unparse(kw.value)
            calls.append((node.args[0].value, kwargs))
    return text, calls, consts


class TestSeedGateFlagsRunbookParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script, cls.calls, cls.consts = parse_script(SCRIPT)
        cls.names = [name for name, _ in cls.calls]
        cls.flags = [n for n in cls.names if n.startswith("--")]
        cls.kwargs = dict(cls.calls)
        cls.doc = pathlib.Path(DOC).read_text(encoding="utf-8")
        cls.doc_flags = set(re.findall(r"--[a-z][a-z0-9-]*", cls.doc))

    def test_argparse_names_exact_order(self):
        self.assertEqual(self.names, [
            "results_dir", "--seeds", "--json", "--self-test", "--cap",
            "--min-pick-success-pct", "--max-closure-mean-mm",
            "--max-closure-max-mm", "--max-saturation-pct",
        ])
        self.assertEqual(self.kwargs["results_dir"]["nargs"], "?")
        self.assertEqual(self.kwargs["--json"].get("action"), "store_true")
        self.assertEqual(self.kwargs["--self-test"].get("action"), "store_true")

    def test_defaults_and_threshold_constants_exact(self):
        self.assertEqual(self.consts["DEFAULT_SEEDS"], (7, 42))
        self.assertEqual(self.consts["DEFAULT_CAP"], 1.40)
        self.assertEqual(self.consts["DEFAULT_MIN_PICK_SUCCESS_PCT"], 100.0)
        self.assertEqual(self.consts["DEFAULT_MAX_CLOSURE_MEAN_MM"], 0.5)
        self.assertEqual(self.consts["DEFAULT_MAX_CLOSURE_MAX_MM"], 5.0)
        self.assertEqual(self.consts["DEFAULT_MAX_SATURATION_PCT"], 5.0)
        # Flag defaults reference those constants (AST-unparsed, not literal).
        self.assertEqual(self.kwargs["--cap"]["default"], "DEFAULT_CAP")
        self.assertEqual(self.kwargs["--min-pick-success-pct"]["default"],
                         "DEFAULT_MIN_PICK_SUCCESS_PCT")
        self.assertEqual(self.kwargs["--max-closure-mean-mm"]["default"],
                         "DEFAULT_MAX_CLOSURE_MEAN_MM")
        self.assertEqual(self.kwargs["--max-closure-max-mm"]["default"],
                         "DEFAULT_MAX_CLOSURE_MAX_MM")
        self.assertEqual(self.kwargs["--max-saturation-pct"]["default"],
                         "DEFAULT_MAX_SATURATION_PCT")
        self.assertIn("(default 1.40)", self.kwargs["--cap"]["help"])
        self.assertIn("(default 7,42)", self.kwargs["--seeds"]["help"])

    def test_doc_flag_set_and_divergence_exact(self):
        self.assertEqual(self.doc_flags, {
            "--belt", "--cubes", "--exists", "--seed",
        })
        # No shared flag spelling: RUNBOOK documents gen_world/main/pkg-config
        # flags, never seed_gate.py flags. --seed (singular, doc) vs
        # --seeds (plural, script) is the pinned near-miss divergence.
        self.assertEqual(set(self.flags) & self.doc_flags, set())
        self.assertIn("--seed", self.doc_flags)
        self.assertIn("--seeds", self.flags)
        self.assertNotIn("seed_gate.py", self.doc)
        self.assertIn("python3 scripts/gen_world.py --seed", self.doc)
        self.assertIn("python3 scripts/main.py --seed", self.doc)
        self.assertIn("pkg-config --exists gz-sim8", self.doc)

    def test_doc_value_anchors_match_script_defaults(self):
        # Seeds 7/42 and 6/6 gate in RUNBOOK match DEFAULT_SEEDS.
        self.assertIn("seeds ‏7 و42 الاتنين 6/6 verified", self.doc)
        self.assertIn("results/run_result_seed7.json", self.doc)
        self.assertIn("results/run_result_seed42.json", self.doc)
        # Torque cap anchor 1.40 N·m appears in both layers.
        self.assertIn("1.40 N·m", self.doc)
        self.assertEqual(self.consts["DEFAULT_CAP"], 1.40)
        # Closure/saturation concepts are documented without flag names.
        self.assertIn("closure_mm", self.doc)
        for flag in self.flags:
            self.assertNotIn(flag, self.doc, flag)

    def test_positional_and_help_anchors_pinned(self):
        self.assertIn("run_result_seed<N>.json", self.kwargs["results_dir"]["help"])
        self.assertIn("control_log_seed<N>.csv", self.kwargs["results_dir"]["help"])
        self.assertIn("Emit JSON instead of text.", self.kwargs["--json"]["help"])
        self.assertIn("Run synthetic self-tests and exit.",
                      self.kwargs["--self-test"]["help"])


if __name__ == "__main__":
    unittest.main()
