"""Static AST contract for scripts/sweep.py (Issue #441).

Never imports or executes the target. This test only reads sweep.py as
text/AST; it mutates no plugin, world, or dynamics literals anywhere.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "sweep.py"


def load():
    src = TARGET.read_text(encoding="utf-8")
    return src, ast.parse(src)


def cli_defaults(tree):
    defaults = {}
    for n in ast.walk(tree):
        if (isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
                and n.func.attr == "add_argument" and n.args
                and isinstance(n.args[0], ast.Constant)):
            kw = {k.arg: k.value for k in n.keywords}
            defaults[n.args[0].value] = kw
    return defaults


class SweepAstContract(unittest.TestCase):
    def test_docstring_separates_analytic_from_measured(self):
        _, tree = load()
        doc = ast.get_docstring(tree) or ""
        self.assertIn("analytic", doc)
        self.assertIn("mistaken for measurements", doc)

    def test_top_level_functions_and_entry_guard(self):
        src, tree = load()
        names = [n.name for n in tree.body if isinstance(n, ast.FunctionDef)]
        self.assertEqual(names, ["write_csv", "analytic", "preflight_point",
                                 "run_point", "gazebo", "main"])
        self.assertIn('if __name__ == "__main__":', src)
        self.assertIn("sys.exit(main())", src)

    def test_cli_args_and_defaults(self):
        _, tree = load()
        args = cli_defaults(tree)
        for flag in ("--analytic", "--gazebo", "--quick", "--force", "--out"):
            self.assertIn(flag, args)
        self.assertEqual(ast.literal_eval(args["--gap"]["default"]), 11.0)
        self.assertEqual(ast.literal_eval(args["--colors"]["default"]), 4)
        self.assertEqual(ast.literal_eval(args["--colors"]["choices"]), (3, 4))
        self.assertEqual(ast.literal_eval(args["--seed"]["default"]), 7)
        self.assertEqual(ast.literal_eval(args["--cubes"]["default"]), 12)
        self.assertEqual(ast.literal_eval(args["--timeout"]["default"]), 1500)

    def test_referenced_result_filenames(self):
        _, tree = load()
        strings = {n.value for n in ast.walk(tree)
                   if isinstance(n, ast.Constant) and isinstance(n.value, str)}
        for name in ("analytic_matrix.csv", "sweep.csv", "control_log.csv",
                     "run_result.json", "scenario_manifest.json",
                     "worlds/pickplace.sdf", "scripts/gen_world.py",
                     "scripts/main.py"):
            self.assertIn(name, strings)
        # No plugin source literal is referenced (hence none mutated here);
        # the docstring only mentions ./plugin/build.sh as a prerequisite.
        self.assertFalse(any("DeltaControl" in s for s in strings))


if __name__ == "__main__":
    unittest.main()
