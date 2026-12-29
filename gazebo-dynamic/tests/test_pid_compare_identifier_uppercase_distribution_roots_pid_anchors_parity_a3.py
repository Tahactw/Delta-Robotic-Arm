"""Static identifier-uppercase parity: pid_compare.py vs PID.md anchors (no import/execution)."""
import ast, collections, pathlib, re, string, unittest
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "pid_compare.py"
DOC = ROOT / "gazebo-dynamic" / "PID.md"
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
        self.assertEqual(len(self.ids), 450)
        self.assertEqual(len(self.distinct), 134)
        self.assertEqual(sum(1 for i in self.ids if not _up(i)), 410)  # no_uppercase_occ
        self.assertEqual(sum(1 for i in self.distinct if not _up(i)), 119)  # no_uppercase_distinct
        self.assertEqual(sum(len(_up(i)) for i in self.ids), 199)  # total_uppercase_chars_occ
        self.assertEqual(sum(len(_up(i)) for i in self.distinct), 73)  # total_uppercase_chars_distinct

    def test_uppercase_chars_exact(self):
        occ = collections.Counter(c for i in self.ids for c in _up(i))
        dist = collections.Counter(c for i in self.distinct for c in _up(i))
        self.assertEqual(dict(sorted(occ.items())), {'A': 15, 'C': 8, 'D': 18, 'E': 13, 'F': 3, 'G': 5, 'I': 15, 'K': 9, 'L': 6, 'M': 7, 'N': 12, 'O': 4, 'P': 20, 'Q': 11, 'R': 12, 'S': 9, 'T': 30, 'U': 2})
        self.assertEqual(dict(sorted(dist.items())), {'A': 6, 'C': 4, 'D': 6, 'E': 4, 'F': 2, 'G': 2, 'I': 6, 'K': 3, 'L': 2, 'M': 3, 'N': 5, 'O': 2, 'P': 8, 'Q': 3, 'R': 5, 'S': 2, 'T': 9, 'U': 1})
        self.assertEqual([c for c in string.ascii_uppercase if occ.get(c, 0) == 0], ['B', 'H', 'J', 'V', 'W', 'X', 'Y', 'Z'])  # absent letters pinned zero
        for c in ['B', 'H', 'J', 'V', 'W', 'X', 'Y', 'Z']:
            self.assertEqual(dist.get(c, 0), 0, c)

    def test_uppercase_per_identifier_and_examples(self):
        self.assertEqual(dict(sorted(collections.Counter(len(_up(i)) for i in self.ids).items())), {0: 410, 2: 16, 4: 3, 5: 8, 6: 4, 7: 2, 8: 2, 11: 2, 13: 3})
        self.assertEqual(dict(sorted(collections.Counter(len(_up(i)) for i in self.distinct).items())), {0: 119, 2: 7, 4: 1, 5: 2, 6: 1, 7: 1, 8: 1, 11: 1, 13: 1})
        for k in [1, 3, 9, 10, 12]:  # absent counts pinned zero
            self.assertEqual(sum(1 for i in self.ids if len(_up(i)) == k), 0, k)
        self.assertEqual(sorted(i for i in self.distinct if len(_up(i)) == 13), ['INTEGRAL_CLAMP'])  # max examples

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
        self.assertEqual(doc.count("kp=8, kd=0.55, ki=1.2"), 1)
        self.assertEqual(doc.count("hard cap 1.40"), 1)  # cap 1.40
        self.assertEqual(doc.count("integral clamp \u00b10.03"), 2)  # clamp 0.03
        self.assertIn("PD seed 42 | interrupted by VM restart, not claimed", doc)  # bench analytic

if __name__ == "__main__":
    unittest.main()
