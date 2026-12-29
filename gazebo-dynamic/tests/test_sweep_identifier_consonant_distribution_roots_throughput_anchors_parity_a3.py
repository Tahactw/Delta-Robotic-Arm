"""Static identifier-consonant parity: sweep.py vs THROUGHPUT.md anchors (no import/execution)."""
import ast, collections, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "sweep.py"
DOC = ROOT / "gazebo-dynamic" / "THROUGHPUT.md"
CONS = set("bcdfghjklmnpqrstvwxyz")

def _identifiers():
    tree = ast.parse(SRC.read_text(encoding="utf-8"))
    out = []
    for n in ast.walk(tree):
        if isinstance(n, ast.Name): out.append(n.id)
        elif isinstance(n, ast.arg): out.append(n.arg)
        elif isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): out.append(n.name)
        elif isinstance(n, ast.Attribute): out.append(n.attr)
    return out

def _cons(i):
    return [c for c in i.lower() if c in CONS]

class TestIdentifierConsonant(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))

    def test_total_distinct_and_roots(self):
        self.assertEqual(len(self.ids), 415)
        self.assertEqual(len(self.distinct), 102)
        self.assertEqual(sum(1 for i in self.ids if not _cons(i)), 0)  # no_consonant_occ
        self.assertEqual(sum(1 for i in self.distinct if not _cons(i)), 0)  # no_consonant_distinct
        self.assertEqual(sum(len(_cons(i)) for i in self.ids), 1310)  # total_consonant_chars_occ

    def test_consonant_chars_exact(self):
        occ = collections.Counter(c for i in self.ids for c in _cons(i))
        dist = collections.Counter(c for i in self.distinct for c in _cons(i))
        self.assertEqual(dict(sorted(occ.items())), {'b': 44, 'c': 72, 'd': 62, 'f': 22, 'g': 63, 'h': 29, 'j': 9, 'k': 7, 'l': 66, 'm': 68, 'n': 103, 'p': 94, 'q': 1, 'r': 204, 's': 224, 't': 165, 'v': 14, 'w': 35, 'x': 10, 'y': 15, 'z': 3})
        self.assertEqual(dict(sorted(dist.items())), {'b': 10, 'c': 25, 'd': 19, 'f': 8, 'g': 13, 'h': 5, 'j': 2, 'k': 4, 'l': 21, 'm': 22, 'n': 31, 'p': 26, 'q': 1, 'r': 58, 's': 53, 't': 47, 'v': 6, 'w': 8, 'x': 6, 'y': 6, 'z': 1})
        for c in "bcdfghjklmnpqrstvwxyz":  # every consonant present, none absent
            self.assertGreater(occ.get(c, 0), 0, c)
            self.assertGreater(dist.get(c, 0), 0, c)

    def test_consonants_per_identifier_and_examples(self):
        self.assertEqual(dict(sorted(collections.Counter(len(_cons(i)) for i in self.ids).items())), {1: 57, 2: 92, 3: 129, 4: 69, 5: 41, 6: 6, 7: 14, 8: 2, 9: 1, 10: 2, 11: 2})
        self.assertEqual(dict(sorted(collections.Counter(len(_cons(i)) for i in self.distinct).items())), {1: 7, 2: 21, 3: 28, 4: 19, 5: 16, 6: 4, 7: 3, 8: 1, 9: 1, 10: 1, 11: 1})
        for k in [0, 12]:  # absent counts pinned zero
            self.assertEqual(sum(1 for i in self.ids if len(_cons(i)) == k), 0, k)
        self.assertEqual(sorted(i for i in self.distinct if len(_cons(i)) == 11), ['MAX_CLAIMED_PER_COLOR'])  # max examples
        self.assertEqual(sorted(i for i in self.distinct if not _cons(i)), [])  # no-consonant examples

    def test_no_identifier_consonant_anchors_in_markdown(self):
        hits = [str(p.relative_to(ROOT)) for p in ROOT.rglob("*.md")
                if ".git" not in p.parts
                and "identifier-consonant" in p.read_text(encoding="utf-8", errors="ignore")]
        self.assertEqual(hits, [])  # code-only divergence pinned
        doc = DOC.read_text(encoding="utf-8")
        for pat in (r"identifier-consonant", r"identifier_consonant", r"consonant"):
            self.assertEqual(len(re.findall(pat, doc, re.I)), 0, pat)

    def test_doc_anchors_kept(self):
        doc = DOC.read_text(encoding="utf-8")
        self.assertEqual(doc.count("12/12"), 2)  # measured 12/12, Dash gate record
        self.assertEqual(doc.count("cycle 10.36 s/cube"), 2)
        self.assertEqual(doc.count("0.79%"), 2)  # saturation 0.79%
        self.assertEqual(doc.count("13.0"), 1)  # withdrawn, not re-measured

if __name__ == "__main__":
    unittest.main()
