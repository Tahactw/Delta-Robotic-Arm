"""Static identifier-initial parity: sweep.py vs THROUGHPUT.md anchors (no import/execution)."""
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

class TestIdentifierInitial(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.occ = collections.Counter(i[0] for i in cls.ids)
        cls.dist = collections.Counter(i[0] for i in set(cls.ids))

    def test_total_distinct_and_roots(self):
        self.assertEqual(len(self.ids), 415)
        self.assertEqual(len(set(self.ids)), 102)
        self.assertEqual(len(self.occ), 31)  # distinct_initials
        roots = (sum(c for k, c in self.occ.items() if k.isupper()),
                 sum(c for k, c in self.occ.items() if k.islower()),
                 self.occ["_"])
        self.assertEqual(roots, (26, 384, 5))  # upper/lower/underscore initial
        self.assertEqual(sum(roots), 415)

    def test_occurrence_initials_exact(self):
        self.assertEqual(dict(sorted(self.occ.items())), {'A': 1, 'B': 3, 'D': 1, 'E': 1, 'G': 2, 'M': 5, 'R': 10, 'S': 2, 'V': 1, '_': 5, 'a': 58, 'b': 16, 'c': 16, 'd': 7, 'e': 14, 'f': 14, 'g': 15, 'i': 7, 'j': 9, 'k': 1, 'l': 5, 'm': 22, 'n': 7, 'o': 27, 'p': 33, 'q': 1, 'r': 65, 's': 46, 't': 10, 'u': 3, 'w': 8})
        self.assertEqual([[k, v] for k, v in self.occ.most_common(5)], [['r', 65], ['a', 58], ['s', 46], ['p', 33], ['o', 27]])
        for ch in ['h', 'v', 'x', 'y', 'z', 'C', 'F', 'H', 'I', 'J', 'K', 'L', 'N', 'O', 'P', 'Q', 'T', 'U', 'W', 'X', 'Y', 'Z']:
            self.assertEqual(self.occ.get(ch, 0), 0, ch)  # absent initials pinned zero

    def test_distinct_initials_and_examples(self):
        self.assertEqual(dict(sorted(self.dist.items())), {'A': 1, 'B': 1, 'D': 1, 'E': 1, 'G': 1, 'M': 2, 'R': 2, 'S': 1, 'V': 1, '_': 3, 'a': 9, 'b': 3, 'c': 3, 'd': 4, 'e': 6, 'f': 5, 'g': 2, 'i': 3, 'j': 2, 'k': 1, 'l': 3, 'm': 7, 'n': 1, 'o': 4, 'p': 7, 'q': 1, 'r': 8, 's': 10, 't': 4, 'u': 1, 'w': 4})
        self.assertEqual(sum(self.dist.values()), 102)
        examples = {k: sorted({i for i in self.ids if i[0] == k})[:3]
                     for k, _ in self.occ.most_common(5)}
        self.assertEqual(examples, {'r': ['r', 'reasons', 'result'], 'a': ['abspath', 'add_argument', 'analytic'], 's': ['sc', 'sc_mod', 'score'], 'p': ['parse_args', 'path', 'per_color'], 'o': ['ok', 'open', 'os']})

    def test_no_identifier_initial_anchors_in_markdown(self):
        hits = [str(p.relative_to(ROOT)) for p in ROOT.rglob("*.md")
                if ".git" not in p.parts
                and "identifier-initial" in p.read_text(encoding="utf-8", errors="ignore")]
        self.assertEqual(hits, [])  # code-only divergence pinned
        doc = DOC.read_text(encoding="utf-8")
        for pat in (r"identifier-initial", r"identifier_initial"):
            self.assertEqual(len(re.findall(pat, doc, re.I)), 0, pat)

    def test_doc_anchors_kept(self):
        doc = DOC.read_text(encoding="utf-8")
        self.assertEqual(doc.count("12/12"), 2)  # measured, Dash gate
        self.assertEqual(doc.count("cycle 10.36 s/cube"), 2)
        self.assertEqual(doc.count("0.79%"), 2)
        self.assertEqual(doc.count("13.0 cubes/min claim are withdrawn"), 1)  # not re-measured

if __name__ == "__main__":
    unittest.main()
