"""log_triage.py name token lengths vs RUNBOOK.md (#3289). Static text only."""
import io, tokenize, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
class NameTokens(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        text = SCRIPT.read_text(encoding="utf-8")
        toks = [t.string for t in
                tokenize.generate_tokens(io.StringIO(text).readline)
                if t.type == tokenize.NAME]
        cls.lengths = Counter(len(x) for x in toks)
        cls.total = len(toks)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_lengths_exact(self):
        self.assertEqual(self.lengths, Counter({4: 213, 10: 88, 6: 166, 11: 28, 8: 58, 3: 210, 9: 73, 5: 141, 7: 63, 18: 24, 23: 10, 26: 3, 24: 3, 14: 26, 16: 8, 17: 18, 19: 5, 21: 4, 15: 20, 2: 103, 1: 84, 13: 7, 12: 12}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 1367)
if __name__ == "__main__":
    unittest.main()
