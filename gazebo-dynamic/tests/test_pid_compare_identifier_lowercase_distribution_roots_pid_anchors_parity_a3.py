"""Static identifier-lowercase parity: pid_compare.py vs PID.md anchors (no import/execution)."""
import ast, collections, pathlib, re, string, unittest
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "pid_compare.py"
DOC = ROOT / "gazebo-dynamic" / "PID.md"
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
        self.assertEqual(len(self.ids), 450)
        self.assertEqual(len(self.distinct), 134)
        self.assertEqual(sum(1 for i in self.ids if not _lo(i)), 51)  # no_lowercase_occ
        self.assertEqual(sum(1 for i in self.distinct if not _lo(i)), 12)  # no_lowercase_distinct
        self.assertEqual(sum(len(_lo(i)) for i in self.ids), 1572)  # total_lowercase_chars_occ
        self.assertEqual(sum(len(_lo(i)) for i in self.distinct), 650)  # total_lowercase_chars_distinct

    def test_lowercase_chars_exact(self):
        occ = collections.Counter(c for i in self.ids for c in _lo(i))
        dist = collections.Counter(c for i in self.distinct for c in _lo(i))
        self.assertEqual(dict(sorted(occ.items())), {'a': 178, 'b': 19, 'c': 38, 'd': 46, 'e': 133, 'f': 37, 'g': 45, 'h': 22, 'i': 70, 'j': 5, 'k': 24, 'l': 80, 'm': 58, 'n': 65, 'o': 96, 'p': 82, 'q': 29, 'r': 127, 's': 131, 't': 135, 'u': 50, 'v': 10, 'w': 29, 'x': 40, 'y': 18, 'z': 5})
        self.assertEqual(dict(sorted(dist.items())), {'a': 69, 'b': 9, 'c': 13, 'd': 22, 'e': 66, 'f': 15, 'g': 22, 'h': 6, 'i': 38, 'j': 2, 'k': 6, 'l': 34, 'm': 27, 'n': 31, 'o': 32, 'p': 34, 'q': 8, 'r': 55, 's': 54, 't': 57, 'u': 22, 'v': 6, 'w': 7, 'x': 6, 'y': 7, 'z': 2})
        self.assertEqual([c for c in string.ascii_lowercase if occ.get(c, 0) == 0], [])  # absent letters pinned zero
        for c in []:
            self.assertEqual(dist.get(c, 0), 0, c)

    def test_lowercase_per_identifier_and_examples(self):
        self.assertEqual(dict(sorted(collections.Counter(len(_lo(i)) for i in self.ids).items())), {0: 51, 1: 89, 2: 34, 3: 79, 4: 89, 5: 29, 6: 18, 7: 18, 8: 13, 9: 8, 10: 3, 11: 9, 12: 4, 14: 3, 15: 2, 18: 1})
        self.assertEqual(dict(sorted(collections.Counter(len(_lo(i)) for i in self.distinct).items())), {0: 12, 1: 12, 2: 8, 3: 22, 4: 24, 5: 11, 6: 9, 7: 8, 8: 9, 9: 4, 10: 2, 11: 5, 12: 3, 14: 2, 15: 2, 18: 1})
        for k in [13, 16, 17]:  # absent counts pinned zero
            self.assertEqual(sum(1 for i in self.ids if len(_lo(i)) == k), 0, k)
        self.assertEqual(sorted(i for i in self.distinct if len(_lo(i)) == 18), ['saturation_fraction'])  # max examples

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
        self.assertEqual(doc.count("kp=8, kd=0.55, ki=1.2"), 1)
        self.assertEqual(doc.count("hard cap 1.40"), 1)  # cap 1.40
        self.assertEqual(doc.count("integral clamp \u00b10.03"), 2)  # clamp 0.03
        self.assertIn("PD seed 42 | interrupted by VM restart, not claimed", doc)  # bench analytic

if __name__ == "__main__":
    unittest.main()
