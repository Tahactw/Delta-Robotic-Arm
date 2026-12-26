"""Static AST contract for scripts/config_check.py (Issue #440).

Never imports or executes the target: source is read as text and parsed
with ast only, so this test cannot run Gazebo or project code.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "config_check.py"


def load():
    src = TARGET.read_text(encoding="utf-8")
    return src, ast.parse(src)


class ConfigCheckAstContract(unittest.TestCase):
    def test_docstring_states_text_only(self):
        _, tree = load()
        doc = ast.get_docstring(tree) or ""
        self.assertIn("never imports project code", doc)
        self.assertIn("never runs Gazebo", doc)

    def test_top_level_names(self):
        _, tree = load()
        names = [n.name for n in tree.body
                 if isinstance(n, (ast.FunctionDef, ast.ClassDef))]
        self.assertEqual(names, [
            "Report", "ParseError", "read_text", "search_one",
            "parse_run_sh", "parse_readme", "parse_runbook", "parse_world",
            "close", "run_checks", "main",
        ])

    def test_entry_guard_and_exit_paths(self):
        src, tree = load()
        self.assertIn('if __name__ == "__main__":', src)
        self.assertIn("sys.exit(main())", src)
        main = next(n for n in tree.body
                    if isinstance(n, ast.FunctionDef) and n.name == "main")
        returns = [ast.unparse(n.value) for n in ast.walk(main)
                   if isinstance(n, ast.Return) and n.value is not None]
        self.assertIn("2", returns)  # parse error
        self.assertIn("1 if failed else 0", returns)

    def test_cli_args_and_referenced_files_and_keys(self):
        _, tree = load()
        strings = {n.value for n in ast.walk(tree)
                   if isinstance(n, ast.Constant) and isinstance(n.value, str)}
        for arg in ("--root", "--run-sh", "--readme", "--runbook",
                    "--world", "--strict", "--json"):
            self.assertIn(arg, strings)
        for name in ("README.md", "RUNBOOK.md"):
            self.assertIn(name, strings)
        for key in ("belt_speed", "belt_track_bounds", "torque_cap",
                    "suction_cap", "seeds", "seed_in_sdf"):
            self.assertIn(key, strings)
        for status in ("PASS", "FAIL", "WARN"):
            self.assertIn(status, strings)

    def test_no_subprocess_or_network(self):
        _, tree = load()
        roots = set()
        for n in tree.body:
            if isinstance(n, ast.Import):
                roots.update(a.name.split(".")[0] for a in n.names)
            elif isinstance(n, ast.ImportFrom) and n.module:
                roots.add(n.module.split(".")[0])
        self.assertEqual(roots, {"__future__", "argparse", "json", "math",
                                 "re", "sys", "xml", "dataclasses", "pathlib"})
        for banned in ("subprocess", "socket", "urllib", "requests"):
            self.assertNotIn(banned, roots)


if __name__ == "__main__":
    unittest.main()
