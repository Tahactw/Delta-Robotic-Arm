"""Static identifier-bigram parity: seed_gate.py vs RUNBOOK.md anchors (no import/execution)."""
import ast, collections, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "seed_gate.py"
DOC = ROOT / "gazebo-dynamic" / "RUNBOOK.md"

def _identifiers():
    tree = ast.parse(SRC.read_text(encoding="utf-8"))
    out = []
    for n in ast.walk(tree):
        if isinstance(n, ast.Name): out.append(n.id)
        elif isinstance(n, ast.arg): out.append(n.arg)
        elif isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): out.append(n.name)
        elif isinstance(n, ast.Attribute): out.append(n.attr)
    return out

def _bigrams(i):
    return [i[k:k+2] for k in range(len(i) - 1)]  # <2 chars contribute none

class TestIdentifierBigram(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))
        cls.occ = [b for i in cls.ids for b in _bigrams(i)]
        cls.dist_b = [b for i in cls.distinct for b in _bigrams(i)]

    def test_total_distinct_and_roots(self):
        self.assertEqual(len(self.ids), 875)
        self.assertEqual(len(self.distinct), 170)
        self.assertEqual(len(self.occ), 5086)  # total bigrams occurrences
        self.assertEqual(len(self.dist_b), 1168)  # total bigrams distinct identifiers
        self.assertEqual(len(set(self.occ)), 317)  # distinct bigram types
        self.assertEqual(len(set(self.dist_b)), 317)
        self.assertEqual(sum(1 for i in self.ids if len(i) < 2), 44)  # no-bigram occ
        self.assertEqual(sum(1 for i in self.distinct if len(i) < 2), 6)  # no-bigram distinct
        self.assertEqual(sorted(i for i in self.distinct if len(i) < 2), ['_', 'c', 'i', 'm', 'r', 's'])

    def test_bigrams_per_identifier_exact(self):
        self.assertEqual(dict(sorted(collections.Counter(len(_bigrams(i)) for i in self.ids).items())), {0: 44, 1: 4, 2: 108, 3: 166, 4: 120, 5: 94, 6: 46, 7: 47, 8: 54, 9: 59, 10: 28, 11: 28, 12: 9, 13: 24, 14: 5, 15: 5, 17: 13, 18: 4, 19: 5, 25: 6, 26: 3, 27: 3})
        self.assertEqual(dict(sorted(collections.Counter(len(_bigrams(i)) for i in self.distinct).items())), {0: 6, 1: 2, 2: 19, 3: 22, 4: 17, 5: 17, 6: 11, 7: 14, 8: 12, 9: 13, 10: 6, 11: 6, 12: 4, 13: 6, 14: 3, 15: 2, 17: 4, 18: 1, 19: 1, 25: 2, 26: 1, 27: 1})
        for k in [16, 20, 21, 22, 23, 24]:  # absent counts pinned zero
            self.assertEqual(sum(1 for i in self.ids if len(_bigrams(i)) == k), 0, k)

    def test_bigram_frequency_exact(self):
        co = collections.Counter(self.occ); cd = collections.Counter(self.dist_b)
        self.assertEqual(max(co.values()), 175)  # maximum bigram frequency
        self.assertEqual(sorted(b for b, c in co.items() if c == max(co.values())), ['at'])
        self.assertEqual(max(cd.values()), 29)
        self.assertEqual(sorted(b for b, c in cd.items() if c == max(cd.values())), ['re'])
        self.assertEqual(sorted(co.items(), key=lambda kv: (-kv[1], kv[0]))[:10], [('at', 175), ('re', 146), ('es', 132), ('ed', 83), ('se', 78), ('st', 78), ('su', 78), ('ta', 77), ('in', 74), ('th', 64)])
        self.assertEqual(sum(1 for c in co.values() if c == 1), 28)  # singleton types

    def test_no_identifier_bigram_anchors_in_markdown(self):
        hits = [str(p.relative_to(ROOT)) for p in ROOT.rglob("*.md")
                if ".git" not in p.parts
                and "identifier-bigram" in p.read_text(encoding="utf-8", errors="ignore")]
        self.assertEqual(hits, [])  # code-only divergence pinned
        doc = DOC.read_text(encoding="utf-8")
        for pat in (r"identifier-bigram", r"identifier_bigram", r"bigram"):
            self.assertEqual(len(re.findall(pat, doc, re.I)), 0, pat)

    def test_doc_anchors_kept(self):
        doc = DOC.read_text(encoding="utf-8")
        self.assertEqual(doc.count("6/6 verified"), 2)  # cap 1.40/6/6 kept
        self.assertEqual(doc.count("seed_gate"), 0)

if __name__ == "__main__":
    unittest.main()
