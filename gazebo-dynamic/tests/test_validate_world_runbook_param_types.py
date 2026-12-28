"""validate_world.py parameter annotations vs RUNBOOK.md (#1479).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "validate_world.py"
RUNBOOK = GD / "RUNBOOK.md"


def param_types():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    out = {}
    for n in tree.body:
        if isinstance(n, ast.FunctionDef):
            args = list(n.args.args) + list(n.args.kwonlyargs)
            if n.args.vararg:
                args.append(n.args.vararg)
            out[n.name] = {
                a.arg: ast.unparse(a.annotation) if a.annotation
                else None for a in args}
    return out


class ValidateWorldParamTypes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.types = param_types()
        cls.runbook = RUNBOOK.read_text(encoding="utf-8")

    def test_key_signatures(self):
        self.assertEqual(self.types["validate_file"], {
            "path": "Path", "model_paths": "Sequence[Path]",
            "plugin_paths": "Sequence[Path]",
            "strict_references": "bool"})
        self.assertEqual(self.types["env_paths"], {"names": "str"})
        self.assertEqual(self.types["element_path"]["parents"],
                         "dict[int, ET.Element]")

    def test_all_annotated(self):
        for fn, params in self.types.items():
            for name, ann in params.items():
                self.assertIsNotNone(ann, f"{fn}.{name}")

    def test_absent_from_runbook(self):
        for name in ("Sequence[FileReport]", "ET.Element",
                     "validate_world"):
            self.assertNotIn(name, self.runbook)


if __name__ == "__main__":
    unittest.main()
