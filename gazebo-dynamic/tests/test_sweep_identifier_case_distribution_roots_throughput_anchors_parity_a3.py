"""Static identifier-case parity: sweep.py vs THROUGHPUT.md anchors (no import/execution)."""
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

def _case(s):
    if len(s) > 4 and s.startswith("__") and s.endswith("__"): return "dunder"
    if s.startswith("_"): return "private"
    alpha = [c for c in s if c.isalpha()]
    if alpha and all(c.isupper() for c in alpha): return "UPPER"
    if alpha and all(c.islower() for c in alpha):
        return "lower_snake" if "_" in s else "lower"
    if "_" not in s and s[0].isupper() and any(c.islower() for c in alpha): return "PascalCase"
    return "mixed"

class TestIdentifierCase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.buckets = collections.Counter(_case(i) for i in cls.ids)

    def test_total_and_distinct(self):
        self.assertEqual(len(self.ids), 415)
        self.assertEqual(len(set(self.ids)), 102)

    def test_case_buckets_exact(self):
        self.assertEqual(dict(sorted(self.buckets.items())), {'PascalCase': 6, 'UPPER': 20, 'dunder': 5, 'lower': 337, 'lower_snake': 47})
        self.assertEqual(sum(self.buckets.values()), 415)

    def test_mixed_absent_and_examples(self):
        self.assertEqual(self.buckets.get("mixed", 0), 0)
        examples = {k: sorted({i for i in self.ids if _case(i) == k})[:3]
                     for k in sorted(self.buckets)}
        self.assertEqual(examples, {'PascalCase': ['ArgumentParser', 'DictWriter', 'Exception'], 'UPPER': ['BELTS', 'GAPS', 'MASSES_G'], 'dunder': ['__doc__', '__file__', '__name__'], 'lower': ['abspath', 'analytic', 'ap'], 'lower_snake': ['add_argument', 'analytic_point', 'mass_g']})

    def test_no_identifier_case_anchors_in_markdown(self):
        hits = [str(p.relative_to(ROOT)) for p in ROOT.rglob("*.md")
                if ".git" not in p.parts
                and "identifier-case" in p.read_text(encoding="utf-8", errors="ignore")]
        self.assertEqual(hits, [])  # code-only divergence pinned
        doc = DOC.read_text(encoding="utf-8")
        for pat in (r"identifier-case", r"identifier_case", r"PascalCase", r"lower_snake", r"dunder"):
            self.assertEqual(len(re.findall(pat, doc, re.I)), 0, pat)

    def test_doc_anchors_kept(self):
        doc = DOC.read_text(encoding="utf-8")
        self.assertEqual(doc.count("cycle 10.36 s/cube"),2)  # measured 12/12, saturation 0.79%
        self.assertEqual(doc.count("saturation 0.79%"),2)
        self.assertEqual(doc.count("13.0 cubes/min claim are withdrawn"),1)  # Dash gate record, not re-measured

if __name__ == "__main__":
    unittest.main()
