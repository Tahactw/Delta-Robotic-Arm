"""config_check.py try statements vs CONTROL.md anchors parity (#2565)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
TRY_HANDLERS = [['OSError'], ['ET.ParseError'], ['ParseError'], ['ValueError']]


def try_handlers(script):
    return [[ast.unparse(h.type) if h.type else None for h in n.handlers]
            for n in ast.walk(ast.parse(script))
            if isinstance(n, (ast.Try, ast.TryStar))]


def errors(script, doc):
    errs = []
    if try_handlers(script) != TRY_HANDLERS:
        errs.append(f"try handlers drifted: {try_handlers(script)}")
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
        self.assertTrue(errors(self.s + "\ntry:\n    pass\nexcept Exception:\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
