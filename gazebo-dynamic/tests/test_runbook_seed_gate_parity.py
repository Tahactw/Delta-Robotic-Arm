"""RUNBOOK.md gate commands vs seed_gate.py CLI parity (#941).

Exact divergence pinned: RUNBOOK documents no seed_gate command or flags
at all, while seed_gate.py defines the argparse surface below. The gate
is never run here; AST/text only.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
FLAGS = {"results_dir", "--seeds", "--json", "--self-test", "--cap",
         "--min-pick-success-pct", "--max-closure-mean-mm",
         "--max-closure-max-mm", "--max-saturation-pct"}


def cli_args(text):
    args = set()
    for node in ast.walk(ast.parse(text)):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) \
                and node.func.attr == "add_argument" and node.args \
                and isinstance(node.args[0], ast.Constant):
            args.add(node.args[0].value)
    return args


def errors(runbook, seed_gate):
    errs = []
    if cli_args(seed_gate) != FLAGS:
        errs.append(f"seed_gate CLI drifted: {sorted(cli_args(seed_gate))}")
    if "seed_gate" in runbook:
        errs.append("RUNBOOK now documents seed_gate; update this divergence pin deliberately")
    for flag in FLAGS - {"results_dir"}:
        if flag in runbook:
            errs.append(f"RUNBOOK now documents {flag}; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.r = (GD / "RUNBOOK.md").read_text()
        self.s = (GD / "scripts/seed_gate.py").read_text()

    def test_divergence_pinned(self):
        self.assertEqual(errors(self.r, self.s), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.r, self.s.replace('"--seeds"', '"--seed-list"')))
        self.assertTrue(errors(self.r + "\npython3 scripts/seed_gate.py --json\n", self.s))


if __name__ == "__main__":
    unittest.main()
