"""Static identifier-consonant parity: seed_gate.py vs RUNBOOK.md anchors (no import/execution)."""
import ast, collections, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "seed_gate.py"
DOC = ROOT / "gazebo-dynamic" / "RUNBOOK.md"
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
        self.assertEqual(len(self.ids), 875)
        self.assertEqual(len(self.distinct), 170)
        self.assertEqual(sum(1 for i in self.ids if not _cons(i)), 10)  # no_consonant_occ
        self.assertEqual(sum(1 for i in self.distinct if not _cons(i)), 2)  # no_consonant_distinct
        self.assertEqual(sum(len(_cons(i)) for i in self.ids), 3658)  # total_consonant_chars_occ

    def test_consonant_chars_exact(self):
        occ = collections.Counter(c for i in self.ids for c in _cons(i))
        dist = collections.Counter(c for i in self.distinct for c in _cons(i))
        self.assertEqual(dict(sorted(occ.items())), {'b': 37, 'c': 239, 'd': 275, 'f': 98, 'g': 51, 'h': 124, 'j': 14, 'k': 33, 'l': 296, 'm': 196, 'n': 209, 'p': 181, 'q': 12, 'r': 539, 's': 600, 't': 576, 'v': 44, 'w': 42, 'x': 59, 'y': 32, 'z': 1})
        self.assertEqual(dict(sorted(dist.items())), {'b': 8, 'c': 58, 'd': 55, 'f': 24, 'g': 12, 'h': 12, 'j': 4, 'k': 6, 'l': 72, 'm': 53, 'n': 49, 'p': 43, 'q': 4, 'r': 118, 's': 109, 't': 109, 'v': 9, 'w': 10, 'x': 21, 'y': 9, 'z': 1})
        for c in "bcdfghjklmnpqrstvwxyz":  # every consonant present, none absent
            self.assertGreater(occ.get(c, 0), 0, c)
            self.assertGreater(dist.get(c, 0), 0, c)

    def test_consonants_per_identifier_and_examples(self):
        self.assertEqual(dict(sorted(collections.Counter(len(_cons(i)) for i in self.ids).items())), {0: 10, 1: 40, 2: 161, 3: 221, 4: 180, 5: 62, 6: 56, 7: 49, 8: 54, 9: 7, 10: 13, 11: 3, 12: 2, 13: 5, 14: 9, 17: 3})
        self.assertEqual(dict(sorted(collections.Counter(len(_cons(i)) for i in self.distinct).items())), {0: 2, 1: 6, 2: 28, 3: 35, 4: 33, 5: 15, 6: 17, 7: 11, 8: 9, 9: 4, 10: 3, 11: 1, 12: 1, 13: 1, 14: 3, 17: 1})
        for k in [15, 16, 18]:  # absent counts pinned zero
            self.assertEqual(sum(1 for i in self.ids if len(_cons(i)) == k), 0, k)
        self.assertEqual(sorted(i for i in self.distinct if len(_cons(i)) == 17), ['DEFAULT_MIN_PICK_SUCCESS_PCT'])  # max examples
        self.assertEqual(sorted(i for i in self.distinct if not _cons(i)), ['_', 'i'])  # no-consonant examples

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
        self.assertEqual(doc.count("6/6 verified"), 2)  # cap 1.40/6/6 kept
        self.assertEqual(doc.count("1.40"), 2)
        self.assertEqual(doc.count("seed_gate"), 0)  # seed_gate unnamed

if __name__ == "__main__":
    unittest.main()
