"""config_check.py function parameters vs CONTROL.md anchors parity (#1348)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
PARAMS = [('read_text', ['path']), ('search_one', ['pattern', 'text', 'what', 'flags']), ('parse_run_sh', ['text']), ('parse_readme', ['text']), ('parse_runbook', ['text']), ('parse_world', ['text']), ('close', ['a', 'b']), ('run_checks', ['root', 'overrides']), ('main', ['argv']), ('add', ['self', 'status', 'name', 'detail']), ('failures', ['self']), ('warnings', ['self']), ('floats', ['tag'])]


def params(script):
    return [(n.name, [a.arg for a in n.args.args])
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.FunctionDef)]


def errors(script, doc):
    errs = []
    if params(script) != PARAMS:
        errs.append(f"function parameters drifted: {params(script)}")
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
        self.assertTrue(errors(self.s.replace("def main(argv", "def main(args"), self.d))


if __name__ == "__main__":
    unittest.main()
