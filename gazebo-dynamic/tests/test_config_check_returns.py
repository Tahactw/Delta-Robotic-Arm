"""config_check.py return annotations vs CONTROL.md anchors parity (#1444)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
RETURNS = [('read_text', 'str'), ('search_one', 're.Match[str]'), ('parse_run_sh', 'tuple[int, float]'), ('parse_readme', 'dict[str, object]'), ('parse_runbook', 'dict[str, object]'), ('parse_world', 'dict[str, object]'), ('close', 'bool'), ('run_checks', 'Report'), ('main', 'int'), ('add', 'None'), ('failures', 'int'), ('warnings', 'int'), ('floats', 'list[float]')]


def returns(script):
    return [(n.name, ast.unparse(n.returns) if n.returns else None)
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.FunctionDef)]


def errors(script, doc):
    errs = []
    if returns(script) != RETURNS:
        errs.append(f"return annotations drifted: {returns(script)}")
    if "config_check" in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/config_check.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\ndef extra() -> int:\n    return 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
