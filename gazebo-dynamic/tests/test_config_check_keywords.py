"""config_check.py call keywords vs CONTROL.md anchors parity (#1841)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
KEYWORDS = [('field', ['default_factory']), ('argparse.ArgumentParser', ['description']), ('parser.add_argument', ['type', 'default', 'help']), ('parser.add_argument', ['type', 'default']), ('parser.add_argument', ['type', 'default']), ('parser.add_argument', ['type', 'default']), ('parser.add_argument', ['type', 'default']), ('parser.add_argument', ['action', 'help']), ('parser.add_argument', ['action', 'help']), ('path.read_text', ['encoding']), ('json.dumps', ['ensure_ascii', 'indent'])]


def keywords(script):
    return [(ast.unparse(n.func), [k.arg for k in n.keywords])
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Call) and n.keywords]


def errors(script, doc):
    errs = []
    if keywords(script) != KEYWORDS:
        errs.append(f"keywords drifted: {keywords(script)}")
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
        self.assertTrue(errors(self.s + "\nprint(1, sep='-')\n", self.d))


if __name__ == "__main__":
    unittest.main()
