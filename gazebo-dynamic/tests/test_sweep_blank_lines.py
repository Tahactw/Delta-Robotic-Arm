"""Blank-line parity for sweep.py vs THROUGHPUT.md (static text only, no import/sim)."""
import pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "sweep.py"
DOC = ROOT / "THROUGHPUT.md"
class BlankLinesTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lines = SCRIPT.read_text().splitlines()
        cls.blanks = [i+1 for i,l in enumerate(cls.lines) if l.strip()==""]
        cls.doc = DOC.read_text()
    def test_exact_counts(self):
        self.assertEqual(len(self.lines), 231)
        self.assertEqual(len(self.blanks), 20)
        self.assertEqual(len(self.lines)-len(self.blanks), 211)
    def test_exact_blank_positions(self):
        self.assertEqual(self.blanks, [3, 6, 11, 51, 55, 60, 61, 70, 71, 82, 83, 86, 112, 113, 177, 178, 200, 201, 228, 229])
        self.assertEqual(self.blanks[0], 3)
        self.assertEqual(self.blanks[-1], 229)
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
        self.assertNotIn("sweep.py blank", self.doc.lower())
    def test_doc_anchors_kept(self):
        for anchor in ['12/12', 'cycle 10.36', 'saturation 0.79%', '13.0 cubes/min claim are withdrawn']:
            self.assertIn(anchor, self.doc)
if __name__ == "__main__":
    unittest.main()
