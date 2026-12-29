"""Static identifier-bigram parity: sweep.py vs THROUGHPUT.md anchors (no import/execution)."""
import ast, collections, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "sweep.py"
DOC = ROOT / "gazebo-dynamic" / "THROUGHPUT.md"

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
        self.assertEqual(len(self.ids), 415)
        self.assertEqual(len(self.distinct), 102)
        self.assertEqual(len(self.occ), 1640)  # total bigrams occurrences
        self.assertEqual(len(self.dist_b), 507)  # total bigrams distinct identifiers
        self.assertEqual(len(set(self.occ)), 231)  # distinct bigram types
        self.assertEqual(len(set(self.dist_b)), 231)
        self.assertEqual(sum(1 for i in self.ids if len(i) < 2), 20)  # no-bigram occ
        self.assertEqual(sum(1 for i in self.distinct if len(i) < 2), 3)  # no-bigram distinct
        self.assertEqual(sorted(i for i in self.distinct if len(i) < 2), ['b', 'm', 'r'])

    def test_bigrams_per_identifier_exact(self):
        self.assertEqual(dict(sorted(collections.Counter(len(_bigrams(i)) for i in self.ids).items())), {0: 20, 1: 40, 2: 71, 3: 112, 4: 34, 5: 45, 6: 22, 7: 30, 8: 15, 9: 8, 10: 1, 11: 10, 13: 3, 14: 2, 20: 2})
        self.assertEqual(dict(sorted(collections.Counter(len(_bigrams(i)) for i in self.distinct).items())), {0: 3, 1: 5, 2: 12, 3: 22, 4: 11, 5: 12, 6: 8, 7: 10, 8: 8, 9: 5, 10: 1, 11: 1, 13: 2, 14: 1, 20: 1})
        for k in [12, 15, 16, 17, 18, 19]:  # absent counts pinned zero
            self.assertEqual(sum(1 for i in self.ids if len(_bigrams(i)) == k), 0, k)

    def test_bigram_frequency_exact(self):
        co = collections.Counter(self.occ); cd = collections.Counter(self.dist_b)
        self.assertEqual(max(co.values()), 42)  # maximum bigram frequency
        self.assertEqual(sorted(b for b, c in co.items() if c == max(co.values())), ['ar'])
        self.assertEqual(max(cd.values()), 11)
        self.assertEqual(sorted(b for b, c in cd.items() if c == max(cd.values())), ['ar'])
        self.assertEqual(sorted(co.items(), key=lambda kv: (-kv[1], kv[0]))[:10], [('ar', 42), ('ro', 37), ('rg', 33), ('en', 30), ('ap', 29), ('es', 29), ('nt', 29), ('in', 27), ('be', 26), ('me', 26)])
        self.assertEqual(sum(1 for c in co.values() if c == 1), 36)  # singleton types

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
        self.assertEqual(doc.count("cycle 10.36 s/cube"), 2)  # measured 12/12, saturation 0.79%
        self.assertEqual(doc.count("12/12"), 2)
        self.assertEqual(doc.count("13.0"), 1)  # withdrawn, Dash gate record

if __name__ == "__main__":
    unittest.main()
