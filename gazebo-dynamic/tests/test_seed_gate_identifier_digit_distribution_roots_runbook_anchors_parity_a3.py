"""Static identifier-digit parity: seed_gate.py vs RUNBOOK.md anchors (no import/execution)."""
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

def _digits(i):
    return [c for c in i if c in "0123456789"]

class TestIdentifierDigit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))

    def test_total_distinct_and_roots(self):
        self.assertEqual(len(self.ids), 875)
        self.assertEqual(len(self.distinct), 170)
        self.assertEqual(sum(1 for i in self.ids if _digits(i)), 0)  # with_digit_occ
        self.assertEqual(sum(1 for i in self.distinct if _digits(i)), 0)  # with_digit_distinct
        self.assertEqual(sum(len(_digits(i)) for i in self.ids), 0)  # total_digit_chars_occ

    def test_digit_chars_exact(self):
        occ = collections.Counter(c for i in self.ids for c in _digits(i))
        dist = collections.Counter(c for i in self.distinct for c in _digits(i))
        self.assertEqual(dict(sorted(occ.items())), {})
        self.assertEqual(dict(sorted(dist.items())), {})
        for d in "0123456789":
            self.assertEqual(occ.get(d, 0), 0, d)  # absent digits pinned zero
            self.assertEqual(dist.get(d, 0), 0, d)

    def test_digits_per_identifier_and_examples(self):
        self.assertEqual(dict(sorted(collections.Counter(len(_digits(i)) for i in self.ids).items())), {0: 875})
        self.assertEqual(dict(sorted(collections.Counter(len(_digits(i)) for i in self.distinct).items())), {0: 170})
        for k in (1, 2, 3):
            self.assertEqual(sum(1 for i in self.ids if len(_digits(i)) == k), 0, k)
        self.assertEqual(sorted({i for i in self.ids if _digits(i)}), [])  # no digit examples

    def test_no_identifier_digit_anchors_in_markdown(self):
        hits = [str(p.relative_to(ROOT)) for p in ROOT.rglob("*.md")
                if ".git" not in p.parts
                and "identifier-digit" in p.read_text(encoding="utf-8", errors="ignore")]
        self.assertEqual(hits, [])  # code-only divergence pinned
        doc = DOC.read_text(encoding="utf-8")
        for pat in (r"identifier-digit", r"identifier_digit"):
            self.assertEqual(len(re.findall(pat, doc, re.I)), 0, pat)

    def test_doc_anchors_kept(self):
        doc = DOC.read_text(encoding="utf-8")
        self.assertEqual(doc.count("1.40"), 2)  # torque cap 1.40
        self.assertEqual(doc.count("6/6 verified"), 2)
        self.assertNotIn("seed_gate", doc)  # script unnamed in RUNBOOK

if __name__ == "__main__":
    unittest.main()
