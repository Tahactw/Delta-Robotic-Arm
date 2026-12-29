"""validate_world.py blank-line runs vs RUNBOOK.md (#3170). Static text only."""
import unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
class BlankLines(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        lines = SCRIPT.read_text(encoding="utf-8").splitlines()
        cls.runs, cur, cls.blank = Counter(), 0, 0
        for x in lines + ["x"]:
            if x.strip() == "":
                cur += 1
                cls.blank += 1
            elif cur:
                cls.runs[cur] += 1
                cur = 0
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_runs_exact(self):
        self.assertEqual(self.runs, Counter({1: 41, 2: 11}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.blank, 63)
if __name__ == "__main__":
    unittest.main()
