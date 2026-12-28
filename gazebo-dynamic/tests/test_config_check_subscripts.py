"""config_check.py subscripts vs CONTROL.md anchors parity (#1901)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SUBSCRIPTS = [('re', 'str'), ('tuple', '(int, float)'), ('dict', '(str, object)'), ('dict', '(str, object)'), ('dict', '(str, object)'), ('list', 'dict[str, str]'), ('list', 'float'), ('sdf', "'track_bounds'"), ('list', 'float'), ('sdf', "'efforts'"), ('list', 'float'), ('sdf', "'suction_caps'"), ('set', 'int'), ('doc', "'seeds'"), ('set', 'int'), ('book', "'seeds'"), ('list', 'float'), ('sdf', "'seeds'"), ('dict', '(str, str)'), ('list', 'float'), ('tuple', '(float, float)'), ('dict', '(str, Path | None)'), ('doc', "'torque_nm'"), ('doc', "'suction_n'"), ('book', "'seed'"), ('list', 'str'), ('__doc__.splitlines()', '0'), ('doc', "'belt_mps'"), ('book', "'belt_mps'"), ('bounds', '0'), ('bounds', '1'), ('doc', "'belt_mps'"), ('book', "'belt_mps'"), ('doc', "'belt_mps'"), ('book', "'belt_mps'"), ('book', "'seed'"), ('c', "'status'"), ('c', "'status'"), ('check', "'status'"), ('check', "'check'"), ('check', "'detail'")]


def subscripts(script):
    out = []
    for n in ast.walk(ast.parse(script)):
        if isinstance(n, ast.Subscript):
            x = n.value
            while isinstance(x, (ast.Attribute, ast.Subscript)):
                x = x.value
            out.append((x.id if isinstance(x, ast.Name) else ast.unparse(x),
                        ast.unparse(n.slice)))
    return out


def errors(script, doc):
    errs = []
    if subscripts(script) != SUBSCRIPTS:
        errs.append(f"subscripts drifted: {subscripts(script)}")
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
        self.assertTrue(errors(self.s + "\n_x = q[0]\n", self.d))


if __name__ == "__main__":
    unittest.main()
