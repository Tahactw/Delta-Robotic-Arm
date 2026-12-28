"""Blank-line parity for pid_compare.py vs PID.md (static text only, no import/sim)."""
import pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "pid_compare.py"
DOC = ROOT / "PID.md"
class BlankLinesTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lines = SCRIPT.read_text().splitlines()
        cls.blanks = [i+1 for i,l in enumerate(cls.lines) if l.strip()==""]
        cls.doc = DOC.read_text()
    def test_exact_counts(self):
        self.assertEqual(len(self.lines), 169)
        self.assertEqual(len(self.blanks), 17)
        self.assertEqual(len(self.lines)-len(self.blanks), 152)
    def test_exact_blank_positions(self):
        self.assertEqual(self.blanks, [2, 5, 19, 26, 31, 32, 41, 42, 79, 80, 104, 105, 113, 125, 143, 166, 167])
        self.assertEqual(self.blanks[0], 2)
        self.assertEqual(self.blanks[-1], 167)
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
        self.assertNotIn("pid_compare.py blank", self.doc.lower())
    def test_doc_anchors_kept(self):
        for anchor in ['kp=8, kd=0.55, ki=1.2', 'integral clamp ±0.03', 'hard cap 1.40']:
            self.assertIn(anchor, self.doc)
if __name__ == "__main__":
    unittest.main()
