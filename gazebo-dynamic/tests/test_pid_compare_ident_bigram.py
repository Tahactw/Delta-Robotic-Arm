"""Static identifier-bigram parity: pid_compare.py vs PID.md anchors (no import/execution)."""
import ast, collections, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "pid_compare.py"
DOC = ROOT / "gazebo-dynamic" / "PID.md"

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
        self.assertEqual(len(self.ids), 450)
        self.assertEqual(len(self.distinct), 134)
        self.assertEqual(len(self.occ), 1412)  # total bigrams occurrences
        self.assertEqual(len(self.dist_b), 629)  # total bigrams distinct identifiers
        self.assertEqual(len(set(self.occ)), 271)  # distinct bigram types
        self.assertEqual(len(set(self.dist_b)), 271)
        self.assertEqual(sum(1 for i in self.ids if len(i) < 2), 104)  # no-bigram occ
        self.assertEqual(sum(1 for i in self.distinct if len(i) < 2), 13)  # no-bigram distinct
        self.assertEqual(sorted(i for i in self.distinct if len(i) < 2), ['_', 'c', 'e', 'f', 'i', 'k', 'm', 'p', 'q', 'r', 't', 'w', 'x'])

    def test_bigrams_per_identifier_exact(self):
        self.assertEqual(dict(sorted(collections.Counter(len(_bigrams(i)) for i in self.ids).items())), {0: 104, 1: 46, 2: 79, 3: 87, 4: 32, 5: 18, 6: 28, 7: 18, 8: 3, 9: 9, 10: 2, 11: 7, 12: 5, 13: 6, 15: 3, 16: 2, 18: 1})
        self.assertEqual(dict(sorted(collections.Counter(len(_bigrams(i)) for i in self.distinct).items())), {0: 13, 1: 11, 2: 22, 3: 22, 4: 12, 5: 8, 6: 11, 7: 12, 8: 2, 9: 5, 10: 1, 11: 4, 12: 3, 13: 3, 15: 2, 16: 2, 18: 1})
        for k in [14, 17]:  # absent counts pinned zero
            self.assertEqual(sum(1 for i in self.ids if len(_bigrams(i)) == k), 0, k)

    def test_bigram_frequency_exact(self):
        co = collections.Counter(self.occ); cd = collections.Counter(self.dist_b)
        self.assertEqual(max(co.values()), 30)  # maximum bigram frequency
        self.assertEqual(sorted(b for b, c in co.items() if c == max(co.values())), ['at'])
        self.assertEqual(max(cd.values()), 15)
        self.assertEqual(sorted(b for b, c in cd.items() if c == max(cd.values())), ['er'])
        self.assertEqual(sorted(co.items(), key=lambda kv: (-kv[1], kv[0]))[:10], [('at', 30), ('er', 26), ('lo', 26), ('pa', 25), ('ma', 23), ('ar', 22), ('ro', 22), ('ax', 21), ('en', 21), ('in', 20)])
        self.assertEqual(sum(1 for c in co.values() if c == 1), 60)  # singleton types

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
        self.assertEqual(doc.count("kp=8, kd=0.55, ki=1.2"), 1)
        self.assertEqual(doc.count("hard cap 1.40"), 1)  # cap 1.40
        self.assertEqual(doc.count("integral clamp \u00b10.03"), 2)  # clamp 0.03
        self.assertIn("PD seed 42 | interrupted by VM restart, not claimed", doc)  # bench analytic

if __name__ == "__main__":
    unittest.main()
