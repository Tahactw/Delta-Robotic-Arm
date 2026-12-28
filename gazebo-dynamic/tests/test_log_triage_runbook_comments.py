"""log_triage.py comment token lengths vs RUNBOOK.md (#3139). Static text only."""
import io, tokenize, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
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
        self.assertEqual(self.lengths, Counter({22: 1, 43: 1, 51: 2, 16: 1, 18: 2, 12: 1, 72: 1}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 9)
if __name__ == "__main__":
    unittest.main()
