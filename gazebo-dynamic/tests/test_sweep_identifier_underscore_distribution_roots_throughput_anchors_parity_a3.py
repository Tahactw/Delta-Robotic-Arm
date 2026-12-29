"""Static identifier-underscore parity: sweep.py vs THROUGHPUT.md anchors (no import/execution)."""
import ast, collections, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "sweep.py"
DOC = ROOT / "gazebo-dynamic" / "THROUGHPUT.md"

def _identifiers():
    tree = ast.parse(SRC.read_text(encoding="utf-8"))
    out = []
    for n in ast.walk(tree):
        if isinstance(n, ast.Name): out.append(n.id)
        elif isinstance(n, ast.arg): out.append(n.arg)
        elif isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): out.append(n.name)
        elif isinstance(n, ast.Attribute): out.append(n.attr)
    return out

def _bucket(s):
    c = s.count("_")
    return str(c) if c < 3 else "3+"

class TestIdentifierUnderscore(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.buckets = collections.Counter(_bucket(i) for i in cls.ids)

    def test_total_and_distinct(self):
        self.assertEqual(len(self.ids), 415)
        self.assertEqual(len(set(self.ids)), 102)

    def test_underscore_buckets_exact(self):
        self.assertEqual(dict(sorted(self.buckets.items())), {'0': 358, '1': 50, '3+': 7})
        self.assertEqual(sum(self.buckets.values()), 415)
        self.assertEqual(self.buckets.get('2', 0), 0)  # bucket 2 absent

    def test_roots_and_examples(self):
        roots = (sum(i.startswith("_") for i in self.ids),
                 sum(i.endswith("_") for i in self.ids),
                 sum("__" in i for i in self.ids),
                 max(i.count("_") for i in self.ids))
        self.assertEqual(roots, (5, 5, 5, 4))  # leading, trailing, contains-__, max
        examples = {k: sorted({i for i in self.ids if _bucket(i) == k})[:3]
                     for k in sorted(self.buckets)}
        self.assertEqual(examples, {'0': ['ArgumentParser', 'BELTS', 'DictWriter'], '1': ['MASSES_G', 'add_argument', 'analytic_point'], '3+': ['MAX_CLAIMED_PER_COLOR', '__doc__', '__file__']})

    def test_no_identifier_underscore_anchors_in_markdown(self):
        hits = [str(p.relative_to(ROOT)) for p in ROOT.rglob("*.md")
                if ".git" not in p.parts
                and "identifier-underscore" in p.read_text(encoding="utf-8", errors="ignore")]
        self.assertEqual(hits, [])  # code-only divergence pinned
        doc = DOC.read_text(encoding="utf-8")
        for pat in (r"identifier-underscore", r"identifier_underscore"):
            self.assertEqual(len(re.findall(pat, doc, re.I)), 0, pat)

    def test_doc_anchors_kept(self):
        doc = DOC.read_text(encoding="utf-8")
        self.assertEqual(doc.count("12/12"), 2)  # measured, Dash gate
        self.assertEqual(doc.count("cycle 10.36 s/cube"), 2)
        self.assertEqual(doc.count("0.79%"), 2)
        self.assertEqual(doc.count("13.0 cubes/min claim are withdrawn"), 1)  # not re-measured

if __name__ == "__main__":
    unittest.main()
