"""KINEMATICS_NOTES.md table vs kinematics.py constants (#260). Agent 2."""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
NAMES = ("Rb", "Rp", "L1", "L2", "ZB")


def table_values(text):
    values = {}
    for name in NAMES:
        m = re.search(rf"\|\s*`{name}`\s*\|\s*([0-9.]+)\s*\|", text)
        if m:
            values[name] = float(m.group(1))
    return values


def script_values(text):
    values = {}
    for node in ast.parse(text).body:
        if isinstance(node, ast.Assign) and isinstance(node.value, ast.Tuple):
            for target, elt in zip(node.targets[0].elts, node.value.elts):
                if isinstance(target, ast.Name) and isinstance(elt, ast.Constant):
                    values[target.id] = elt.value
        elif isinstance(node, ast.Assign) and isinstance(node.value, ast.Constant):
            for target in node.targets:
                if isinstance(target, ast.Name):
                    values[target.id] = node.value.value
    return {k: values[k] for k in NAMES if k in values}


class KinematicsNotes(unittest.TestCase):
    def setUp(self):
        self.notes = (ROOT / "KINEMATICS_NOTES.md").read_text()
        self.script = (ROOT / "scripts" / "kinematics.py").read_text()

    def test_exact_agreement(self):
        self.assertEqual(table_values(self.notes), script_values(self.script))
        self.assertEqual(set(table_values(self.notes)), set(NAMES))

    def test_mutation_fails(self):
        mutated = self.notes.replace("| `L2` | 0.3157 |", "| `L2` | 0.3164 |")
        self.assertNotEqual(table_values(mutated), script_values(self.script))


if __name__ == "__main__":
    unittest.main()
