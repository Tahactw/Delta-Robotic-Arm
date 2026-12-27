"""log_triage.py raised exceptions vs RUNBOOK.md anchors (#1385).

Static only: AST/text, target never imported/executed.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "log_triage.py"
RUNBOOK = GD / "RUNBOOK.md"


def raised_and_caught():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    raised, caught, classes = set(), set(), {}
    for n in ast.walk(tree):
        if isinstance(n, ast.Raise) and isinstance(n.exc, ast.Call) \
                and isinstance(n.exc.func, ast.Name):
            raised.add(n.exc.func.id)
        if isinstance(n, ast.ExceptHandler) and n.type is not None:
            for sub in ast.walk(n.type):
                if isinstance(sub, ast.Name):
                    caught.add(sub.id)
                if isinstance(sub, ast.Attribute):
                    caught.add(f"{sub.value.id}.{sub.attr}"
                               if isinstance(sub.value, ast.Name)
                               else sub.attr)
        if isinstance(n, ast.ClassDef):
            classes[n.name] = [b.id for b in n.bases
                               if isinstance(b, ast.Name)]
    return raised, caught, classes


class LogTriageExceptions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raised, cls.caught, cls.classes = raised_and_caught()
        cls.runbook = RUNBOOK.read_text(encoding="utf-8")

    def test_raised_set_exact(self):
        self.assertEqual(self.raised, {"DataError"})
        self.assertEqual(self.classes["DataError"], ["Exception"])

    def test_caught_set(self):
        for name in ("TypeError", "ValueError", "OSError",
                     "UnicodeDecodeError", "json.JSONDecodeError",
                     "csv.Error", "DataError"):
            self.assertIn(name, self.caught)

    def test_absent_from_runbook(self):
        for name in ("DataError", "JSONDecodeError", "UnicodeDecodeError"):
            self.assertNotIn(name, self.runbook)


if __name__ == "__main__":
    unittest.main()
