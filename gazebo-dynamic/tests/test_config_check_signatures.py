"""config_check.py function signatures vs CONTROL.md anchors parity (#2865)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SIGNATURES = [('read_text', ['path'], None, [], None), ('search_one', ['pattern', 'text', 'what', 'flags'], None, [], None), ('parse_run_sh', ['text'], None, [], None), ('parse_readme', ['text'], None, [], None), ('parse_runbook', ['text'], None, [], None), ('parse_world', ['text'], None, [], None), ('close', ['a', 'b'], None, [], None), ('run_checks', ['root', 'overrides'], None, [], None), ('main', ['argv'], None, [], None), ('add', ['self', 'status', 'name', 'detail'], None, [], None), ('failures', ['self'], None, [], None), ('warnings', ['self'], None, [], None), ('floats', ['tag'], None, [], None)]


def signatures(script):
    out = []
    for n in ast.walk(ast.parse(script)):
        if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)):
            a = n.args
            out.append((n.name,
                        [x.arg for x in a.posonlyargs + a.args],
                        a.vararg.arg if a.vararg else None,
                        [x.arg for x in a.kwonlyargs],
                        a.kwarg.arg if a.kwarg else None))
    return out


def errors(script, doc):
    errs = []
    if signatures(script) != SIGNATURES:
        errs.append(f"signatures drifted: {signatures(script)}")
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
        self.assertTrue(errors(self.s + "\ndef _q(x):\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
