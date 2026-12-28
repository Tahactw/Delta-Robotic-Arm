"""Static parity: sweep.py argparse flags vs THROUGHPUT.md flag anchors (#1289).

Stdlib only; parses sweep.py as AST and THROUGHPUT.md as text. Target code
is never imported or executed. Divergence is pinned exactly as-is.
"""
import ast
import os
import pathlib
import re
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..")
SCRIPT = os.path.join(ROOT, "scripts", "sweep.py")
DOC = os.path.join(ROOT, "THROUGHPUT.md")


def add_argument_calls(path):
    tree = ast.parse(pathlib.Path(path).read_text(encoding="utf-8"))
    calls = []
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
    return calls


class TestSweepFlagsThroughputParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.calls = add_argument_calls(SCRIPT)
        cls.flags = [name for name, _ in cls.calls]
        cls.kwargs = dict(cls.calls)
        cls.script = pathlib.Path(SCRIPT).read_text(encoding="utf-8")
        cls.doc = pathlib.Path(DOC).read_text(encoding="utf-8")
        cls.doc_flags = set(re.findall(r"--[a-z][a-z0-9-]*", cls.doc))

    def test_argparse_flags_exact_order(self):
        self.assertEqual(self.flags, [
            "--analytic", "--gazebo", "--quick", "--force", "--gap",
            "--colors", "--seed", "--cubes", "--timeout", "--out",
        ])

    def test_argparse_defaults_and_actions_exact(self):
        for flag in ("--analytic", "--gazebo", "--quick", "--force"):
            self.assertEqual(self.kwargs[flag].get("action"), "store_true", flag)
            self.assertNotIn("default", self.kwargs[flag], flag)
        self.assertEqual(self.kwargs["--gap"]["default"], 11.0)
        self.assertEqual(self.kwargs["--colors"]["default"], 4)
        self.assertEqual(self.kwargs["--colors"]["choices"], (3, 4))
        self.assertEqual(self.kwargs["--seed"]["default"], 7)
        self.assertEqual(self.kwargs["--cubes"]["default"], 12)
        self.assertEqual(self.kwargs["--timeout"]["default"], 1500)
        self.assertIsNone(self.kwargs["--out"]["default"])

    def test_doc_flag_set_and_divergence_exact(self):
        self.assertEqual(self.doc_flags, {
            "--cubes", "--force", "--gazebo", "--max-sim", "--quick",
        })
        self.assertEqual(set(self.flags) & self.doc_flags, {
            "--cubes", "--force", "--gazebo", "--quick",
        })
        # Doc-only: --max-sim belongs to main.py, not sweep.py.
        self.assertEqual(self.doc_flags - set(self.flags), {"--max-sim"})
        self.assertIn("`main.py --max-sim`", self.doc)
        # Script-only flags have no THROUGHPUT.md anchor.
        self.assertEqual(set(self.flags) - self.doc_flags, {
            "--analytic", "--colors", "--gap", "--out", "--seed", "--timeout",
        })

    def test_doc_command_anchors_match_shared_flags(self):
        self.assertIn("python3 scripts/sweep.py --gazebo --quick", self.doc)
        self.assertIn("python3 scripts/sweep.py --gazebo", self.doc)
        self.assertIn("`--force` overrides", self.doc)
        self.assertIn("fell back to the `--cubes` default", self.doc)
        # Measured-verified anchor (Dash gate record, not re-measured here).
        self.assertIn("MEASURED-VERIFIED 12/12", self.doc)
        self.assertIn("cycle 10.36 s/cube", self.doc)
        self.assertIn("saturation 0.79%", self.doc)
        # --quick help carries the same verified point; --colors default 4
        # diverges from the documented 3-colour verified point.
        self.assertIn("12 cubes, 3 colours, 12/12 measured", self.kwargs["--quick"]["help"])
        self.assertIn("12 cubes, 3 colours", self.doc)

    def test_passthrough_flags_and_mode_exclusion_pinned(self):
        # --belt/--no-video are passed to main.py, not sweep argparse flags.
        self.assertNotIn("--belt", self.flags)
        self.assertNotIn("--no-video", self.flags)
        self.assertIn('"--belt", str(belt), "--no-video"', self.script)
        self.assertIn('ap.error("choose exactly one of --analytic / --gazebo")',
                      self.script)


if __name__ == "__main__":
    unittest.main()
