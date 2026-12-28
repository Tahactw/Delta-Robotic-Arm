"""config_check.py raise statements vs CONTROL.md anchors parity (#1811)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
RAISES = ["ParseError(f'could not parse {what}')", "ParseError(f'cannot read {path}: {exc}')", "ParseError(f'world SDF is not well-formed XML: {exc}')", "ParseError(f'SDF <{tag}> has no value')", "ParseError(f'SDF <{tag}> value {elem.text!r} is not finite')", "ParseError(f'SDF <{tag}> value {elem.text!r} is not numeric')"]


def raises(script):
    return [ast.unparse(n.exc) if n.exc else None
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Raise)]


def errors(script, doc):
    errs = []
    if raises(script) != RAISES:
        errs.append(f"raises drifted: {raises(script)}")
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
        self.assertTrue(errors(self.s + "\nraise RuntimeError('x')\n", self.d))


if __name__ == "__main__":
    unittest.main()
