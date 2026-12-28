"""validate_world.py name token lengths vs RUNBOOK.md (#3290). Static text only."""
import io, tokenize, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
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
        self.assertEqual(self.lengths, Counter({4: 359, 10: 86, 6: 240, 11: 21, 8: 88, 2: 236, 3: 327, 5: 231, 7: 173, 9: 38, 16: 4, 18: 2, 12: 29, 13: 14, 17: 11, 14: 10, 22: 3, 15: 12, 1: 68, 20: 8}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 1960)
if __name__ == "__main__":
    unittest.main()
