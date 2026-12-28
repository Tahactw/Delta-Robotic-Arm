"""config_check.py parameter annotations vs CONTROL.md anchors parity (#1474)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
PARAM_TYPES = [('read_text', [('path', 'Path')]), ('search_one', [('pattern', 'str'), ('text', 'str'), ('what', 'str'), ('flags', 'int')]), ('parse_run_sh', [('text', 'str')]), ('parse_readme', [('text', 'str')]), ('parse_runbook', [('text', 'str')]), ('parse_world', [('text', 'str')]), ('close', [('a', 'float'), ('b', 'float')]), ('run_checks', [('root', 'Path'), ('overrides', 'dict[str, Path | None]')]), ('main', [('argv', 'list[str] | None')]), ('add', [('self', None), ('status', 'str'), ('name', 'str'), ('detail', 'str')]), ('failures', [('self', None)]), ('warnings', [('self', None)]), ('floats', [('tag', 'str')])]


def param_types(script):
    return [(n.name, [(a.arg, ast.unparse(a.annotation) if a.annotation else None)
                       for a in n.args.args])
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.FunctionDef)]


def errors(script, doc):
    errs = []
    if param_types(script) != PARAM_TYPES:
        errs.append(f"parameter annotations drifted: {param_types(script)}")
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
        self.assertTrue(errors(self.s + "\ndef extra(x: int):\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
