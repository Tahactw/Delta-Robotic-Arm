"""Static identifier-lowercase parity: seed_gate.py vs RUNBOOK.md anchors (no import/execution)."""
import ast, collections, pathlib, re, string, unittest
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "seed_gate.py"
DOC = ROOT / "gazebo-dynamic" / "RUNBOOK.md"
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
        self.assertEqual(len(self.ids), 875)
        self.assertEqual(len(self.distinct), 170)
        self.assertEqual(sum(1 for i in self.ids if not _lo(i)), 28)  # no_lowercase_occ
        self.assertEqual(sum(1 for i in self.distinct if not _lo(i)), 9)  # no_lowercase_distinct
        self.assertEqual(sum(len(_lo(i)) for i in self.ids), 5230)  # total_lowercase_chars_occ
        self.assertEqual(sum(len(_lo(i)) for i in self.distinct), 1087)  # total_lowercase_chars_distinct

    def test_lowercase_chars_exact(self):
        occ = collections.Counter(c for i in self.ids for c in _lo(i))
        dist = collections.Counter(c for i in self.distinct for c in _lo(i))
        self.assertEqual(dict(sorted(occ.items())), {'a': 449, 'b': 37, 'c': 214, 'd': 229, 'e': 604, 'f': 81, 'g': 50, 'h': 124, 'i': 265, 'j': 13, 'k': 30, 'l': 273, 'm': 166, 'n': 198, 'o': 280, 'p': 156, 'q': 10, 'r': 519, 's': 565, 't': 536, 'u': 267, 'v': 42, 'w': 42, 'x': 47, 'y': 32, 'z': 1})
        self.assertEqual(dict(sorted(dist.items())), {'a': 83, 'b': 8, 'c': 49, 'd': 43, 'e': 144, 'f': 18, 'g': 11, 'h': 12, 'i': 65, 'j': 3, 'k': 5, 'l': 64, 'm': 43, 'n': 44, 'o': 61, 'p': 37, 'q': 3, 'r': 110, 's': 95, 't': 95, 'u': 49, 'v': 8, 'w': 10, 'x': 17, 'y': 9, 'z': 1})
        self.assertEqual([c for c in string.ascii_lowercase if occ.get(c, 0) == 0], [])  # absent letters pinned zero
        for c in []:
            self.assertEqual(dist.get(c, 0), 0, c)

    def test_lowercase_per_identifier_and_examples(self):
        self.assertEqual(dict(sorted(collections.Counter(len(_lo(i)) for i in self.ids).items())), {0: 28, 1: 36, 2: 4, 3: 120, 4: 160, 5: 120, 6: 95, 7: 75, 8: 51, 9: 37, 10: 63, 11: 29, 12: 10, 13: 20, 14: 5, 15: 6, 16: 11, 17: 5})
        self.assertEqual(dict(sorted(collections.Counter(len(_lo(i)) for i in self.distinct).items())), {0: 9, 1: 5, 2: 2, 3: 21, 4: 25, 5: 17, 6: 17, 7: 14, 8: 17, 9: 9, 10: 10, 11: 7, 12: 4, 13: 5, 14: 2, 15: 2, 16: 3, 17: 1})
        for k in []:  # absent counts pinned zero
            self.assertEqual(sum(1 for i in self.ids if len(_lo(i)) == k), 0, k)
        self.assertEqual(sorted(i for i in self.distinct if len(_lo(i)) == 17), ['min_pick_success_pct'])  # max examples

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
        self.assertEqual(doc.count("6/6 verified"), 2)  # cap 1.40/6/6 kept
        self.assertEqual(doc.count("1.40"), 2)
        self.assertEqual(doc.count("seed_gate"), 0)  # seed_gate unnamed

if __name__ == "__main__":
    unittest.main()
