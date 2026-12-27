"""Static parity: pid_compare.py argparse flags vs PID.md flag anchors (#1291).

Stdlib only; parses pid_compare.py as AST and PID.md as text. Target code
is never imported or executed. Divergence is pinned exactly as-is.
Bench layer is analytic, not Gazebo-measured.
"""
import ast
import os
import pathlib
import re
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..")
SCRIPT = os.path.join(ROOT, "scripts", "pid_compare.py")
DOC = os.path.join(ROOT, "PID.md")


def parse_script(path):
    text = pathlib.Path(path).read_text(encoding="utf-8")
    tree = ast.parse(text)
    calls, consts = [], {}
    for node in tree.body:
        if isinstance(node, ast.Assign):
            try:
                value = ast.literal_eval(node.value)
            except (ValueError, SyntaxError):
                continue
            if len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
                consts[node.targets[0].id] = value
            elif (len(node.targets) == 1
                    and isinstance(node.targets[0], ast.Tuple)
                    and isinstance(value, tuple)):
                for elt, item in zip(node.targets[0].elts, value):
                    if isinstance(elt, ast.Name):
                        consts[elt.id] = item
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


class TestPidCompareFlagsPidMdParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.script, cls.calls, cls.consts = parse_script(SCRIPT)
        cls.flags = [name for name, _ in cls.calls]
        cls.kwargs = dict(cls.calls)
        cls.doc = pathlib.Path(DOC).read_text(encoding="utf-8")
        cls.doc_flags = set(re.findall(r"--[a-z][a-z0-9-]*", cls.doc))

    def test_argparse_flags_exact_order(self):
        self.assertEqual(self.flags, ["--log", "--out-dir"])

    def test_argparse_defaults_and_actions_exact(self):
        self.assertEqual(self.kwargs["--log"].get("action"), "append")
        self.assertEqual(self.kwargs["--log"]["default"], [])
        self.assertIn("LABEL=path/to/control_log.csv", self.kwargs["--log"]["help"])
        self.assertIn("repeatable", self.kwargs["--log"]["help"])
        self.assertEqual(self.kwargs["--out-dir"]["default"], "results")

    def test_doc_has_no_flag_anchors_divergence_pinned(self):
        # PID.md documents no CLI flags at all: both script flags are
        # script-only, and there is no doc-only flag.
        self.assertEqual(self.doc_flags, set())
        self.assertEqual(set(self.flags) - self.doc_flags, {"--log", "--out-dir"})
        for flag in self.flags:
            self.assertNotIn(flag, self.doc, flag)
        # The script itself is named in the doc, without its flags.
        self.assertIn("scripts/pid_compare.py", self.doc)

    def test_doc_value_anchors_match_script_constants(self):
        self.assertEqual(self.consts["KP"], 8.0)
        self.assertEqual(self.consts["KD"], 0.55)
        self.assertEqual(self.consts["KI_PID"], 1.2)
        self.assertEqual(self.consts["INTEGRAL_CLAMP"], 0.03)
        self.assertIn("kp=8, kd=0.55, ki=1.2", self.doc)
        self.assertIn("integral clamp ±0.03", self.doc)
        self.assertIn("hard cap 1.40 N·m", self.doc)
        self.assertIn("cap 1.40 N*m", self.script)
        # Cap value itself is imported, not defined in pid_compare.py.
        self.assertIn("TORQUE_CAP_NM", self.script)
        self.assertNotIn("TORQUE_CAP_NM", self.consts)

    def test_output_anchors_match_out_dir_default(self):
        # --out-dir default "results" + fixed filenames = doc data anchor.
        self.assertIn("results/pid_compare.{json,csv,png}", self.doc)
        self.assertIn('"pid_compare.json"', self.script)
        self.assertIn("os.makedirs(args.out_dir, exist_ok=True)", self.script)
        # --log layer is Gazebo-log parsing; bench layer stays analytic.
        self.assertIn("Gazebo control_log.csv parsing (--log LABEL=path)",
                      self.script)
        self.assertIn("deterministic step bench", self.doc)
        self.assertIn("not a cycle prediction", self.doc)


if __name__ == "__main__":
    unittest.main()
