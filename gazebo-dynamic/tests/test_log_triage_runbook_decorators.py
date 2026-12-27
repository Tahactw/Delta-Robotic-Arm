"""log_triage.py decorator names vs RUNBOOK.md anchors (#1565).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "log_triage.py"
RUNBOOK = GD / "RUNBOOK.md"


def decorators():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    out = {}
    for n in ast.walk(tree):
        if isinstance(n, (ast.FunctionDef, ast.ClassDef)) \
                and n.decorator_list:
            out[n.name] = [ast.unparse(d) for d in n.decorator_list]
    return out


class LogTriageDecorators(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.decos = decorators()
        cls.runbook = RUNBOOK.read_text(encoding="utf-8")

    def test_decorators_exact(self):
        self.assertEqual(self.decos, {
            "SeedTriage": ["dataclass"],
            "stale_rows": ["property"],
            "Thresholds": ["dataclass(frozen=True)"]})

    def test_name_set(self):
        names = {d.split("(")[0] for ds in self.decos.values()
                 for d in ds}
        self.assertEqual(names, {"dataclass", "property"})

    def test_absent_from_runbook(self):
        for name in ("dataclass", "log_triage"):
            self.assertNotIn(name, self.runbook)


if __name__ == "__main__":
    unittest.main()
