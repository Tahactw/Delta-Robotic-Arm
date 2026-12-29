"""log_triage.py number token lengths vs RUNBOOK.md (#3322). Static text only."""
import io, tokenize, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/log_triage.py"
DOC = GD / "RUNBOOK.md"
class NumberTokens(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        text = SCRIPT.read_text(encoding="utf-8")
        toks = [t.string for t in
                tokenize.generate_tokens(io.StringIO(text).readline)
                if t.type == tokenize.NUMBER]
        cls.lengths = Counter(len(x) for x in toks)
        cls.total = len(toks)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_lengths_exact(self):
        self.assertEqual(self.lengths, Counter({4: 5, 3: 26, 1: 64, 5: 5, 2: 10}))
    def test_absent_from_doc(self):
        for name in ('log_triage',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 110)
if __name__ == "__main__":
    unittest.main()
