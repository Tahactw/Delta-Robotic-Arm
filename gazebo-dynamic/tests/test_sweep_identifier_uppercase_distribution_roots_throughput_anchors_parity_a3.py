"""Static identifier-uppercase parity: sweep.py vs THROUGHPUT.md anchors (no import/execution)."""
import ast, collections, pathlib, re, string, unittest
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "sweep.py"
DOC = ROOT / "gazebo-dynamic" / "THROUGHPUT.md"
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
        self.assertEqual(len(self.ids), 415)
        self.assertEqual(len(self.distinct), 102)
        self.assertEqual(sum(1 for i in self.ids if not _up(i)), 389)  # no_uppercase_occ
        self.assertEqual(sum(1 for i in self.distinct if not _up(i)), 91)  # no_uppercase_distinct
        self.assertEqual(sum(len(_up(i)) for i in self.ids), 131)  # total_uppercase_chars_occ
        self.assertEqual(sum(len(_up(i)) for i in self.distinct), 52)  # total_uppercase_chars_distinct

    def test_uppercase_chars_exact(self):
        occ = collections.Counter(c for i in self.ids for c in _up(i))
        dist = collections.Counter(c for i in self.distinct for c in _up(i))
        self.assertEqual(dict(sorted(occ.items())), {'A': 11, 'B': 3, 'C': 4, 'D': 3, 'E': 14, 'G': 6, 'I': 2, 'L': 7, 'M': 7, 'O': 22, 'P': 5, 'R': 14, 'S': 16, 'T': 13, 'V': 1, 'W': 1, 'X': 2})
        self.assertEqual(dict(sorted(dist.items())), {'A': 6, 'B': 1, 'C': 2, 'D': 2, 'E': 8, 'G': 3, 'I': 1, 'L': 3, 'M': 3, 'O': 4, 'P': 3, 'R': 4, 'S': 6, 'T': 3, 'V': 1, 'W': 1, 'X': 1})
        self.assertEqual([c for c in string.ascii_uppercase if occ.get(c, 0) == 0], ['F', 'H', 'J', 'K', 'N', 'Q', 'U', 'Y', 'Z'])  # absent letters pinned zero
        for c in ['F', 'H', 'J', 'K', 'N', 'Q', 'U', 'Y', 'Z']:
            self.assertEqual(dist.get(c, 0), 0, c)

    def test_uppercase_per_identifier_and_examples(self):
        self.assertEqual(dict(sorted(collections.Counter(len(_up(i)) for i in self.ids).items())), {0: 389, 1: 3, 2: 3, 4: 11, 5: 3, 6: 1, 7: 3, 18: 2})
        self.assertEqual(dict(sorted(collections.Counter(len(_up(i)) for i in self.distinct).items())), {0: 91, 1: 2, 2: 3, 4: 2, 5: 1, 6: 1, 7: 1, 18: 1})
        for k in [3, 8, 17]:  # absent counts pinned zero
            self.assertEqual(sum(1 for i in self.ids if len(_up(i)) == k), 0, k)
        self.assertEqual(sorted(i for i in self.distinct if len(_up(i)) == 18), ['MAX_CLAIMED_PER_COLOR'])  # max examples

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
        self.assertEqual(doc.count("12/12"), 2)  # measured 12/12, Dash gate record
        self.assertEqual(doc.count("cycle 10.36 s/cube"), 2)
        self.assertEqual(doc.count("0.79%"), 2)  # saturation 0.79%
        self.assertEqual(doc.count("13.0"), 1)  # withdrawn, not re-measured

if __name__ == "__main__":
    unittest.main()
