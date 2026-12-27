"""config_check.py decorators vs CONTROL.md anchors parity (#1561)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
DECORATORS = [('Report', ['dataclass']), ('ParseError', []), ('read_text', []), ('search_one', []), ('parse_run_sh', []), ('parse_readme', []), ('parse_runbook', []), ('parse_world', []), ('close', []), ('run_checks', []), ('main', []), ('add', []), ('failures', ['property']), ('warnings', ['property']), ('floats', [])]


def decorators(script):
    return [(n.name, [ast.unparse(d) for d in n.decorator_list])
            for n in ast.walk(ast.parse(script))
            if isinstance(n, (ast.FunctionDef, ast.ClassDef))]


def errors(script, doc):
    errs = []
    if decorators(script) != DECORATORS:
        errs.append(f"decorators drifted: {decorators(script)}")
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
        self.assertTrue(errors(self.s + "\n@staticmethod\ndef extra():\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
