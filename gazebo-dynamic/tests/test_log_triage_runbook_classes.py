"""log_triage.py top-level classes vs RUNBOOK.md anchors (#1538).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "log_triage.py"
RUNBOOK = GD / "RUNBOOK.md"


def classes():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return {n.name: ([ast.unparse(b) for b in n.bases],
                     [ast.unparse(d) for d in n.decorator_list])
            for n in tree.body if isinstance(n, ast.ClassDef)}


class LogTriageClasses(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.classes = classes()
        cls.runbook = RUNBOOK.read_text(encoding="utf-8")

    def test_classes_exact(self):
        self.assertEqual(self.classes, {
            "DataError": (["Exception"], []),
            "SeedTriage": ([], ["dataclass"]),
            "Thresholds": ([], ["dataclass(frozen=True)"])})

    def test_dataclass_count(self):
        decos = [d for _, ds in self.classes.values() for d in ds]
        self.assertEqual(len(decos), 2)

    def test_absent_from_runbook(self):
        for name in ("DataError", "SeedTriage", "Thresholds",
                     "log_triage"):
            self.assertNotIn(name, self.runbook)


if __name__ == "__main__":
    unittest.main()
