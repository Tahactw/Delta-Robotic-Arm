"""Static parity: pid_compare.py default argument values vs PID.md (#1318).

Stdlib only; AST/text parsing, target code never imported or executed.
Bench layer is analytic; Layer 2 in PID.md is Dash's measured gate,
PD seed 42 not claimed. Divergences pinned as-is.
"""
import ast, os, pathlib, unittest
ROOT = os.path.join(os.path.dirname(__file__), "..")
SRC = os.path.join(ROOT, "scripts", "pid_compare.py")
DOC = os.path.join(ROOT, "PID.md")

def parse(path):
    text = pathlib.Path(path).read_text(encoding="utf-8")
    tree = ast.parse(text); consts, args = {}, {}
    for node in tree.body:
        if isinstance(node, ast.Assign):
            for target, value in zip(node.targets, [node.value] * len(node.targets)):
                names = [e.id for e in target.elts] if isinstance(target, ast.Tuple) \
                    else [target.id] if isinstance(target, ast.Name) else []
                values = value.elts if isinstance(value, ast.Tuple) and len(names) > 1 else [value]
                for name, val in zip(names, values):
                    try: consts[name] = ast.literal_eval(val)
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

class TestPidCompareDefaultsPidParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.consts, cls.args, cls.src = parse(SRC)
        cls.doc = pathlib.Path(DOC).read_text(encoding="utf-8")

    def test_exact_argument_defaults(self):
        self.assertEqual(list(self.args), ["--log", "--out-dir"])
        self.assertEqual(self.args["--log"]["action"], "append")
        self.assertEqual(self.args["--log"]["default"], [])
        self.assertEqual(self.args["--out-dir"], {"default": "results"})

    def test_flags_have_no_pid_md_anchor_but_out_dir_matches_data_path(self):
        self.assertNotIn("--log", self.doc)
        self.assertNotIn("--out-dir", self.doc)
        # default out-dir is the results/ prefix of the documented data files
        self.assertIn("results/pid_compare.{json,csv,png}", self.doc)
        self.assertEqual(self.args["--out-dir"]["default"], "results")
        # empty --log default = bench-only run, gazebo layer empty by default
        self.assertIn("gazebo = {}", self.src)
        self.assertIn("PD seed 42", self.doc)
        self.assertIn("not claimed", self.doc)

    def test_gain_and_clamp_defaults_match_doc(self):
        self.assertEqual((self.consts["KP"], self.consts["KD"], self.consts["KI_PID"]),
                         (8.0, 0.55, 1.2))
        self.assertIn("kp=8, kd=0.55, ki=1.2", self.doc)
        self.assertIn("PD = same everything, `ki=0`", self.doc)
        self.assertEqual(self.consts["INTEGRAL_CLAMP"], 0.03)
        self.assertIn("integral clamp ±0.03", self.doc)
        self.assertAlmostEqual(self.consts["INTEGRAL_CLAMP"] * self.consts["KI_PID"], 0.036)
        self.assertIn("authority\nat 0.036 N·m", self.doc)

    def test_cap_is_imported_not_a_literal_default(self):
        # divergence pinned: script imports TORQUE_CAP_NM, doc states 1.40
        self.assertIn("from control import TorqueController, FeedforwardParams, TORQUE_CAP_NM",
                      self.src)
        self.assertNotIn("TORQUE_CAP_NM = 1.4", self.src)
        self.assertIn("hard cap 1.40 N·m", self.doc)
        self.assertIn("peak τ", self.doc)

    def test_bench_default_anchors_match_doc(self):
        self.assertEqual((self.consts["DAMPING"], self.consts["FRICTION"]), (0.02, 0.011))
        self.assertIn("damping 0.02", self.doc); self.assertIn("friction 0.011", self.doc)
        self.assertEqual((self.consts["Q_START"], self.consts["Q_STEP"],
                          self.consts["T_END"], self.consts["DT"]),
                         (0.24, 0.20, 3.0, 0.001))
        self.assertIn("step 0.24→0.44 rad, 3 s @ 1 ms", self.doc)
        self.assertEqual(self.consts["Q_START"] + self.consts["Q_STEP"], 0.44)
        # default payload pair (0, 50 g) and ki sweep incl. shipped 1.2
        self.assertIn("for payload in (0.0, 0.05):", self.src)
        self.assertIn("payload 50 g", self.doc)
        self.assertIn("(0.0, 0.3, 0.6, 1.2, 2.4, 4.8)", self.src)
        self.assertIn("ki 0 / 0.3 / 0.6 /\n1.2 / 2.4 / 4.8", self.doc)

if __name__ == "__main__":
    unittest.main()
