"""main.py CLI argument names vs RUNBOOK.md flags parity pin (#1078, Agent 1).

Static only: AST-parse gazebo-dynamic/scripts/main.py and read
gazebo-dynamic/RUNBOOK.md as text; never import or execute main.py.
Pins current divergence exactly: RUNBOOK documents only the three
flags run.sh passes, while main.py accepts five more.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MAIN = ROOT / "gazebo-dynamic" / "scripts" / "main.py"
RUNBOOK = ROOT / "gazebo-dynamic" / "RUNBOOK.md"

# add_argument('--...') names in declaration order in main.py.
EXPECTED_CLI_FLAGS = [
    "--seed", "--cubes", "--belt", "--max-sim", "--video",
    "--no-video", "--vision-realism", "--control-realism",
]
# Flags on RUNBOOK's documented `python3 scripts/main.py ...` line.
EXPECTED_RUNBOOK_MAIN_FLAGS = ["--seed", "--cubes", "--belt"]
# CLI flags RUNBOOK never documents for main.py (divergence, as-is).
EXPECTED_UNDOCUMENTED = [
    "--max-sim", "--video", "--no-video",
    "--vision-realism", "--control-realism",
]
FLAG_RE = re.compile(r"--[a-zA-Z0-9][a-zA-Z0-9_-]*")


def _cli_flags(tree):
    flags = []
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and node.func.attr == "add_argument"
                and node.args
                and isinstance(node.args[0], ast.Constant)
                and isinstance(node.args[0].value, str)):
            flags.append(node.args[0].value)
    return flags


class MainCliRunbookParityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tree = ast.parse(MAIN.read_text(encoding="utf-8"))
        cls.runbook = RUNBOOK.read_text(encoding="utf-8")
        cls.cli_flags = _cli_flags(cls.tree)

    def test_cli_argument_names_exact(self):
        self.assertEqual(self.cli_flags, EXPECTED_CLI_FLAGS)
        self.assertEqual(len(self.cli_flags), len(set(self.cli_flags)))

    def test_runbook_main_invocation_flags(self):
        lines = [ln for ln in self.runbook.splitlines()
                 if "scripts/main.py" in ln and "--" in ln]
        self.assertEqual(len(lines), 1)
        self.assertEqual(FLAG_RE.findall(lines[0]),
                         EXPECTED_RUNBOOK_MAIN_FLAGS)

    def test_documented_flags_are_real_cli_flags(self):
        # Parity direction that must hold: every flag RUNBOOK tells
        # the reader to pass to main.py is accepted by main.py, in
        # the same relative order as declared.
        documented = EXPECTED_RUNBOOK_MAIN_FLAGS
        self.assertTrue(set(documented) <= set(self.cli_flags))
        positions = [self.cli_flags.index(f) for f in documented]
        self.assertEqual(positions, sorted(positions))

    def test_undocumented_cli_flags_pinned(self):
        undocumented = [f for f in self.cli_flags
                        if f not in EXPECTED_RUNBOOK_MAIN_FLAGS]
        self.assertEqual(undocumented, EXPECTED_UNDOCUMENTED)
        for flag in EXPECTED_UNDOCUMENTED:
            self.assertNotIn(flag, self.runbook)

    def test_runbook_all_flags_inventory(self):
        # Every --flag anywhere in RUNBOOK: the three main.py flags
        # plus pkg-config's --exists (not a main.py flag).
        self.assertEqual(sorted(set(FLAG_RE.findall(self.runbook))),
                         ["--belt", "--cubes", "--exists", "--seed"])
        self.assertIn("pkg-config --exists", self.runbook)
        self.assertNotIn("--exists", self.cli_flags)


if __name__ == "__main__":
    unittest.main()
