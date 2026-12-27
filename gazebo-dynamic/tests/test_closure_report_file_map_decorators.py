"""closure_report.py decorator names vs FILE_MAP.md (#1567).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "closure_report.py"
FILE_MAP = GD / "FILE_MAP.md"


def decorators():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return {n.name: [ast.unparse(d) for d in n.decorator_list]
            for n in ast.walk(tree)
            if isinstance(n, (ast.FunctionDef, ast.ClassDef))
            and n.decorator_list}


class ClosureDecorators(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.decos = decorators()
        cls.script = SCRIPT.read_text(encoding="utf-8")
        cls.file_map = FILE_MAP.read_text(encoding="utf-8")

    def test_decorators_empty(self):
        # Current state: no decorators anywhere.
        self.assertEqual(self.decos, {})

    def test_no_at_decorator_lines(self):
        lines = [ln for ln in self.script.splitlines()
                 if ln.lstrip().startswith("@")]
        self.assertEqual(lines, [])

    def test_absent_from_file_map(self):
        for name in ("dataclass", "closure_report"):
            self.assertNotIn(name, self.file_map)


if __name__ == "__main__":
    unittest.main()
