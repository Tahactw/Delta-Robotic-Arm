"""validate_world.py string token prefixes vs RUNBOOK.md (#3353). Static text only.

F-string tokens are excluded: tokenize splits them from Python 3.12,
so excluding f-prefixed STRING tokens keeps counts version-stable.
"""
import io, re, tokenize, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
class StringTokens(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        text = SCRIPT.read_text(encoding="utf-8")
        toks = [t.string for t in
                tokenize.generate_tokens(io.StringIO(text).readline)
                if t.type == tokenize.STRING]
        cls.prefixes = Counter()
        for s in toks:
            m = re.match(r"(?i)([rubf]*)['\"]", s)
            p = m.group(1).lower() if m else "?"
            if "f" in p:
                continue
            cls.prefixes[p or "plain"] += 1
        cls.total = sum(cls.prefixes.values())
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_prefixes_exact(self):
        self.assertEqual(self.prefixes, Counter({'plain': 281, 'r': 2, 'b': 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 284)
if __name__ == "__main__":
    unittest.main()
