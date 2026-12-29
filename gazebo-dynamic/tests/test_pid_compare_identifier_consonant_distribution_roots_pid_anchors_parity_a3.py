"""Static identifier-consonant parity: pid_compare.py vs PID.md anchors (no import/execution)."""
import ast, collections, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "pid_compare.py"
DOC = ROOT / "gazebo-dynamic" / "PID.md"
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
        self.assertEqual(len(self.ids), 450)
        self.assertEqual(len(self.distinct), 134)
        self.assertEqual(sum(1 for i in self.ids if not _cons(i)), 24)  # no_consonant_occ
        self.assertEqual(sum(1 for i in self.distinct if not _cons(i)), 3)  # no_consonant_distinct
        self.assertEqual(sum(len(_cons(i)) for i in self.ids), 1195)  # total_consonant_chars_occ

    def test_consonant_chars_exact(self):
        occ = collections.Counter(c for i in self.ids for c in _cons(i))
        dist = collections.Counter(c for i in self.distinct for c in _cons(i))
        self.assertEqual(dict(sorted(occ.items())), {'b': 19, 'c': 46, 'd': 64, 'f': 40, 'g': 50, 'h': 22, 'j': 5, 'k': 33, 'l': 86, 'm': 65, 'n': 77, 'p': 102, 'q': 40, 'r': 139, 's': 140, 't': 165, 'v': 10, 'w': 29, 'x': 40, 'y': 18, 'z': 5})
        self.assertEqual(dict(sorted(dist.items())), {'b': 9, 'c': 17, 'd': 28, 'f': 17, 'g': 24, 'h': 6, 'j': 2, 'k': 9, 'l': 36, 'm': 30, 'n': 36, 'p': 42, 'q': 11, 'r': 60, 's': 56, 't': 66, 'v': 6, 'w': 7, 'x': 6, 'y': 7, 'z': 2})
        for c in "bcdfghjklmnpqrstvwxyz":  # every consonant present, none absent
            self.assertGreater(occ.get(c, 0), 0, c)
            self.assertGreater(dist.get(c, 0), 0, c)

    def test_consonants_per_identifier_and_examples(self):
        self.assertEqual(dict(sorted(collections.Counter(len(_cons(i)) for i in self.ids).items())), {0: 24, 1: 111, 2: 114, 3: 100, 4: 39, 5: 24, 6: 13, 7: 9, 8: 9, 9: 4, 10: 2, 11: 1})
        self.assertEqual(dict(sorted(collections.Counter(len(_cons(i)) for i in self.distinct).items())), {0: 3, 1: 17, 2: 30, 3: 30, 4: 18, 5: 13, 6: 7, 7: 6, 8: 5, 9: 2, 10: 2, 11: 1})
        for k in [12]:  # absent counts pinned zero
            self.assertEqual(sum(1 for i in self.ids if len(_cons(i)) == k), 0, k)
        self.assertEqual(sorted(i for i in self.distinct if len(_cons(i)) == 11), ['FeedforwardParams'])  # max examples
        self.assertEqual(sorted(i for i in self.distinct if not _cons(i)), ['_', 'e', 'i'])  # no-consonant examples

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
        self.assertEqual(doc.count("kp=8, kd=0.55, ki=1.2"), 1)
        self.assertEqual(doc.count("hard cap 1.40"), 1)  # cap 1.40
        self.assertEqual(doc.count("integral clamp \u00b10.03"), 2)  # clamp 0.03
        self.assertIn("PD seed 42 | interrupted by VM restart, not claimed", doc)  # bench analytic

if __name__ == "__main__":
    unittest.main()
