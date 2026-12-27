"""log_triage.py call kwargs vs RUNBOOK.md (#1845). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
def kwargs():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    out = Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.Call):
            for k in n.keywords:
                out[k.arg if k.arg else "**"] += 1
    return out
class Kwargs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.kwargs = kwargs()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_kwargs_exact(self):
        self.assertEqual(self.kwargs, Counter({'frozen':2,'default_factory':1,'seed':1,'encoding':4,'description':1,'nargs':1,'default':8,'help':4,'type':6,'action':2,'torque_cap':1,'closure_warn_mm':1,'closure_fail_mm':1,'burst_rows':1,'max_saturation_pct':1,'stale_gap_factor':1,'closure':5,'verified':2,'taus':2,'times':1,'newline':1,'**':1,'file':1,'indent':1}))
    def test_absent_from_doc(self):
        for name in ('default_factory', 'log_triage'):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.kwargs.values()), 50)
if __name__ == "__main__":
    unittest.main()
