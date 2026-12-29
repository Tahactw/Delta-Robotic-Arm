"""Static identifier-lowercase parity: sweep.py vs THROUGHPUT.md anchors (no import/execution)."""
import ast, collections, pathlib, re, string, unittest
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "sweep.py"
DOC = ROOT / "gazebo-dynamic" / "THROUGHPUT.md"
LO = set(string.ascii_lowercase)

def _identifiers():
    tree = ast.parse(SRC.read_text(encoding="utf-8"))
    out = []
    for n in ast.walk(tree):
        if isinstance(n, ast.Name): out.append(n.id)
        elif isinstance(n, ast.arg): out.append(n.arg)
        elif isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): out.append(n.name)
        elif isinstance(n, ast.Attribute): out.append(n.attr)
    return out

def _lo(i):
    return [c for c in i if c in LO]

class TestIdentifierLowercase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))

    def test_total_distinct_and_roots(self):
        self.assertEqual(len(self.ids), 415)
        self.assertEqual(len(self.distinct), 102)
        self.assertEqual(sum(1 for i in self.ids if not _lo(i)), 20)  # no_lowercase_occ
        self.assertEqual(sum(1 for i in self.distinct if not _lo(i)), 6)  # no_lowercase_distinct
        self.assertEqual(sum(len(_lo(i)) for i in self.ids), 1848)  # total_lowercase_chars_occ
        self.assertEqual(sum(len(_lo(i)) for i in self.distinct), 529)  # total_lowercase_chars_distinct

    def test_lowercase_chars_exact(self):
        occ = collections.Counter(c for i in self.ids for c in _lo(i))
        dist = collections.Counter(c for i in self.distinct for c in _lo(i))
        self.assertEqual(dict(sorted(occ.items())), {'a': 166, 'b': 41, 'c': 68, 'd': 59, 'e': 164, 'f': 22, 'g': 57, 'h': 29, 'i': 81, 'j': 9, 'k': 7, 'l': 59, 'm': 61, 'n': 103, 'o': 144, 'p': 89, 'q': 1, 'r': 190, 's': 208, 't': 152, 'u': 65, 'v': 13, 'w': 34, 'x': 8, 'y': 15, 'z': 3})
        self.assertEqual(dict(sorted(dist.items())), {'a': 39, 'b': 9, 'c': 23, 'd': 17, 'e': 56, 'f': 8, 'g': 10, 'h': 5, 'i': 35, 'j': 2, 'k': 4, 'l': 18, 'm': 19, 'n': 31, 'o': 40, 'p': 23, 'q': 1, 'r': 54, 's': 47, 't': 44, 'u': 20, 'v': 5, 'w': 7, 'x': 5, 'y': 6, 'z': 1})
        self.assertEqual([c for c in string.ascii_lowercase if occ.get(c, 0) == 0], [])  # absent letters pinned zero
        for c in []:
            self.assertEqual(dist.get(c, 0), 0, c)

    def test_lowercase_per_identifier_and_examples(self):
        self.assertEqual(dict(sorted(collections.Counter(len(_lo(i)) for i in self.ids).items())), {0: 20, 1: 20, 2: 40, 3: 72, 4: 105, 5: 45, 6: 30, 7: 30, 8: 28, 9: 4, 10: 5, 11: 11, 12: 1, 13: 2, 14: 2})
        self.assertEqual(dict(sorted(collections.Counter(len(_lo(i)) for i in self.distinct).items())), {0: 6, 1: 3, 2: 5, 3: 13, 4: 22, 5: 12, 6: 9, 7: 9, 8: 13, 9: 3, 10: 2, 11: 2, 12: 1, 13: 1, 14: 1})
        for k in []:  # absent counts pinned zero
            self.assertEqual(sum(1 for i in self.ids if len(_lo(i)) == k), 0, k)
        self.assertEqual(sorted(i for i in self.distinct if len(_lo(i)) == 14), ['preflight_point'])  # max examples

    def test_no_identifier_lowercase_anchors_in_markdown(self):
        hits = [str(p.relative_to(ROOT)) for p in ROOT.rglob("*.md")
                if ".git" not in p.parts
                and "identifier-lowercase" in p.read_text(encoding="utf-8", errors="ignore")]
        self.assertEqual(hits, [])  # code-only divergence pinned
        doc = DOC.read_text(encoding="utf-8")
        for pat in (r"identifier-lowercase", r"identifier_lowercase", r"lowercase"):
            self.assertEqual(len(re.findall(pat, doc, re.I)), 0, pat)

    def test_doc_anchors_kept(self):
        doc = DOC.read_text(encoding="utf-8")
        self.assertEqual(doc.count("12/12"), 2)  # measured 12/12, Dash gate record
        self.assertEqual(doc.count("cycle 10.36 s/cube"), 2)
        self.assertEqual(doc.count("0.79%"), 2)  # saturation 0.79%
        self.assertEqual(doc.count("13.0"), 1)  # withdrawn, not re-measured

if __name__ == "__main__":
    unittest.main()
