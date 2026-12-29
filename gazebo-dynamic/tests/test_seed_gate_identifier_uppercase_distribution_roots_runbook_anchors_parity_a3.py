"""Static identifier-uppercase parity: seed_gate.py vs RUNBOOK.md anchors (no import/execution)."""
import ast, collections, pathlib, re, string, unittest
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "seed_gate.py"
DOC = ROOT / "gazebo-dynamic" / "RUNBOOK.md"
UP = set(string.ascii_uppercase)

def _identifiers():
    tree = ast.parse(SRC.read_text(encoding="utf-8"))
    out = []
    for n in ast.walk(tree):
        if isinstance(n, ast.Name): out.append(n.id)
        elif isinstance(n, ast.arg): out.append(n.arg)
        elif isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): out.append(n.name)
        elif isinstance(n, ast.Attribute): out.append(n.attr)
    return out

def _up(i):
    return [c for c in i if c in UP]

class TestIdentifierUppercase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))

    def test_total_distinct_and_roots(self):
        self.assertEqual(len(self.ids), 875)
        self.assertEqual(len(self.distinct), 170)
        self.assertEqual(sum(1 for i in self.ids if not _up(i)), 786)  # no_uppercase_occ
        self.assertEqual(sum(1 for i in self.distinct if not _up(i)), 144)  # no_uppercase_distinct
        self.assertEqual(sum(len(_up(i)) for i in self.ids), 473)  # total_uppercase_chars_occ
        self.assertEqual(sum(len(_up(i)) for i in self.distinct), 167)  # total_uppercase_chars_distinct

    def test_uppercase_chars_exact(self):
        occ = collections.Counter(c for i in self.ids for c in _up(i))
        dist = collections.Counter(c for i in self.distinct for c in _up(i))
        self.assertEqual(dict(sorted(occ.items())), {'A': 44, 'C': 25, 'D': 46, 'E': 71, 'F': 17, 'G': 1, 'I': 11, 'J': 1, 'K': 3, 'L': 23, 'M': 30, 'N': 11, 'O': 21, 'P': 25, 'Q': 2, 'R': 20, 'S': 35, 'T': 40, 'U': 33, 'V': 2, 'X': 12})
        self.assertEqual(dict(sorted(dist.items())), {'A': 16, 'C': 9, 'D': 12, 'E': 25, 'F': 6, 'G': 1, 'I': 5, 'J': 1, 'K': 1, 'L': 8, 'M': 10, 'N': 5, 'O': 8, 'P': 6, 'Q': 1, 'R': 8, 'S': 14, 'T': 14, 'U': 12, 'V': 1, 'X': 4})
        self.assertEqual([c for c in string.ascii_uppercase if occ.get(c, 0) == 0], ['B', 'H', 'W', 'Y', 'Z'])  # absent letters pinned zero
        for c in ['B', 'H', 'W', 'Y', 'Z']:
            self.assertEqual(dist.get(c, 0), 0, c)

    def test_uppercase_per_identifier_and_examples(self):
        self.assertEqual(dict(sorted(collections.Counter(len(_up(i)) for i in self.ids).items())), {0: 786, 1: 29, 2: 35, 3: 4, 6: 1, 8: 2, 10: 4, 12: 2, 22: 3, 23: 6, 24: 3})
        self.assertEqual(dict(sorted(collections.Counter(len(_up(i)) for i in self.distinct).items())), {0: 144, 1: 7, 2: 8, 3: 2, 6: 1, 8: 1, 10: 2, 12: 1, 22: 1, 23: 2, 24: 1})
        for k in [5, 7, 9, 11, 13, 21]:  # absent counts pinned zero
            self.assertEqual(sum(1 for i in self.ids if len(_up(i)) == k), 0, k)
        self.assertEqual(sorted(i for i in self.distinct if len(_up(i)) == 24), ['DEFAULT_MIN_PICK_SUCCESS_PCT'])  # max examples

    def test_no_identifier_uppercase_anchors_in_markdown(self):
        hits = [str(p.relative_to(ROOT)) for p in ROOT.rglob("*.md")
                if ".git" not in p.parts
                and "identifier-uppercase" in p.read_text(encoding="utf-8", errors="ignore")]
        self.assertEqual(hits, [])  # code-only divergence pinned
        doc = DOC.read_text(encoding="utf-8")
        for pat in (r"identifier-uppercase", r"identifier_uppercase", r"uppercase"):
            self.assertEqual(len(re.findall(pat, doc, re.I)), 0, pat)

    def test_doc_anchors_kept(self):
        doc = DOC.read_text(encoding="utf-8")
        self.assertEqual(doc.count("6/6 verified"), 2)  # cap 1.40/6/6 kept
        self.assertEqual(doc.count("1.40"), 2)
        self.assertEqual(doc.count("seed_gate"), 0)  # seed_gate unnamed

if __name__ == "__main__":
    unittest.main()
