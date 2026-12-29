"""validate_world.py comment token lengths vs RUNBOOK.md (#3140). Static text only."""
import io, tokenize, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
class Comments(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        text = SCRIPT.read_text(encoding="utf-8")
        toks = [t for t in tokenize.generate_tokens(io.StringIO(text).readline)
                if t.type == tokenize.COMMENT]
        cls.lengths = Counter(len(t.string) for t in toks)
        cls.total = len(toks)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_lengths_exact(self):
        self.assertEqual(self.lengths, Counter({22: 1, 70: 1, 50: 1, 73: 1, 62: 2, 48: 1, 68: 1, 35: 1, 44: 1, 74: 1, 66: 1, 37: 1, 64: 1, 65: 2, 60: 2, 58: 1, 43: 1, 18: 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 21)
if __name__ == "__main__":
    unittest.main()
