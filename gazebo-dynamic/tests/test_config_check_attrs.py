"""config_check.py attribute accesses vs CONTROL.md anchors parity (#2625)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
ATTRS = ['Match', 'json', 'search', 'ParseError', 'iter', 'ArgumentParser', 'add_argument', 'add_argument', 'add_argument', 'add_argument', 'add_argument', 'add_argument', 'add_argument', 'parse_args', 'run_sh', 'readme', 'runbook', 'world', 'checks', 'exit', 'append', 'read_text', 'group', 'group', 'group', 'group', 'group', 'fromstring', 'iter', 'get', 'get', 'get', 'get', 'add', 'add', 'add', 'add', 'add', 'add', 'add', 'add', 'parent', 'root', 'json', 'failures', 'strict', 'checks', 'group', 'group', 'text', 'append', 'findtext', 'findtext', 'add', 'add', 'add', 'add', 'add', 'add', 'add', 'add', 'parent', 'warnings', 'dumps', 'checks', 'checks', 'I', 'group', 'group', 'group', 'group', 'isfinite', 'get', 'splitlines', 'failures', 'warnings', 'checks', 'failures', 'warnings', 'strip', 'resolve', 'dumps', 'text', 'text', 'text']


def attrs(script):
    return [n.attr
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Attribute)]


def errors(script, doc):
    errs = []
    if attrs(script) != ATTRS:
        errs.append(f"attrs drifted: {attrs(script)}")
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
        self.assertTrue(errors(self.s + "\nq.x\n", self.d))


if __name__ == "__main__":
    unittest.main()
