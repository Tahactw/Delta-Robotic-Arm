"""Blank-line parity for seed_gate.py vs RUNBOOK.md (static text only, no import/sim)."""
import pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "seed_gate.py"
DOC = ROOT / "RUNBOOK.md"
class BlankLinesTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lines = SCRIPT.read_text().splitlines()
        cls.blanks = [i+1 for i,l in enumerate(cls.lines) if l.strip()==""]
        cls.doc = DOC.read_text()
    def test_exact_counts(self):
        self.assertEqual(len(self.lines), 422)
        self.assertEqual(len(self.blanks), 49)
        self.assertEqual(len(self.lines)-len(self.blanks), 373)
    def test_exact_blank_positions(self):
        self.assertEqual(self.blanks, [3, 7, 15, 20, 24, 32, 39, 47, 49, 60, 68, 69, 72, 73, 87, 91, 92, 100, 101, 107, 108, 132, 133, 142, 143, 174, 175, 206, 207, 214, 215, 243, 244, 270, 271, 275, 280, 282, 292, 318, 328, 331, 332, 348, 349, 376, 377, 419, 420])
        self.assertEqual(self.blanks[0], 3)
        self.assertEqual(self.blanks[-1], 420)
    def test_runs_and_whitespace_only(self):
        runs=[]; cur=0
        for l in self.lines:
            cur = cur+1 if l.strip()=="" else 0
            runs.append(cur)
        self.assertEqual(max(runs), 2)
        self.assertEqual(sum(1 for l in self.lines if l!="" and l.strip()==""), 0)
    def test_no_documented_blank_line_anchors(self):
        # Code-only divergence pinned: doc names no blank-line anchor.
        self.assertEqual(re.findall(r"blank[- ]line", self.doc, re.I), [])
        self.assertNotIn("seed_gate.py blank", self.doc.lower())
    def test_doc_anchors_kept(self):
        for anchor in ['1.40', '6/6 verified']:
            self.assertIn(anchor, self.doc)
if __name__ == "__main__":
    unittest.main()
