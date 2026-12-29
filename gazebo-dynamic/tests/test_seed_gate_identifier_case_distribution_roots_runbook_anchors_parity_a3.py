"""Static identifier-case parity: seed_gate.py vs RUNBOOK.md anchors (no import/execution)."""
import ast, collections, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "seed_gate.py"
DOC = ROOT / "gazebo-dynamic" / "RUNBOOK.md"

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
        self.assertEqual(len(self.ids), 875)
        self.assertEqual(len(set(self.ids)), 170)

    def test_case_buckets_exact(self):
        self.assertEqual(dict(sorted(self.buckets.items())), {'PascalCase': 69, 'UPPER': 20, 'dunder': 3, 'lower': 644, 'lower_snake': 120, 'private': 19})
        self.assertEqual(sum(self.buckets.values()), 875)

    def test_mixed_absent_and_examples(self):
        self.assertEqual(self.buckets.get("mixed", 0), 0)
        examples = {k: sorted({i for i in self.ids if _case(i) == k})[:3]
                     for k in sorted(self.buckets)}
        self.assertEqual(examples, {'PascalCase': ['ArgumentParser', 'DataError', 'DictReader'], 'UPPER': ['DEFAULT_CAP', 'DEFAULT_MAX_CLOSURE_MAX_MM', 'DEFAULT_MAX_CLOSURE_MEAN_MM'], 'dunder': ['__doc__', '__file__', '__name__'], 'lower': ['abs', 'all', 'any'], 'lower_snake': ['add_argument', 'build_parser', 'closure_max'], 'private': ['_', '_parse_finite', '_require_int']})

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
        self.assertEqual(doc.count("1.40"),2)  # torque cap 1.40
        self.assertEqual(doc.count("6/6 verified"),2)
        self.assertNotIn("seed_gate",doc)

if __name__ == "__main__":
    unittest.main()
