"""Static identifier-initial parity: pid_compare.py vs PID.md anchors (no import/execution)."""
import ast, collections, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "scripts" / "pid_compare.py"
DOC = ROOT / "gazebo-dynamic" / "PID.md"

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
        self.assertEqual(len(self.ids), 450)
        self.assertEqual(len(set(self.ids)), 134)
        self.assertEqual(len(self.occ), 30)  # distinct_initials
        roots = (sum(c for k, c in self.occ.items() if k.isupper()),
                 sum(c for k, c in self.occ.items() if k.islower()),
                 self.occ["_"])
        self.assertEqual(roots, (40, 393, 17))  # upper/lower/underscore initial
        self.assertEqual(sum(roots), 450)

    def test_occurrence_initials_exact(self):
        self.assertEqual(dict(sorted(self.occ.items())), {'A': 1, 'D': 9, 'F': 3, 'I': 3, 'K': 9, 'Q': 9, 'T': 6, '_': 17, 'a': 30, 'b': 6, 'c': 20, 'd': 3, 'e': 12, 'f': 19, 'g': 11, 'i': 14, 'j': 5, 'k': 14, 'l': 15, 'm': 21, 'n': 6, 'o': 15, 'p': 43, 'q': 21, 'r': 42, 's': 36, 't': 30, 'u': 6, 'w': 6, 'x': 18})
        self.assertEqual([[k, v] for k, v in self.occ.most_common(5)], [['p', 43], ['r', 42], ['s', 36], ['t', 30], ['a', 30]])
        for ch in ['h', 'v', 'y', 'z', 'B', 'C', 'E', 'G', 'H', 'J', 'L', 'M', 'N', 'O', 'P', 'R', 'S', 'U', 'V', 'W', 'X', 'Y', 'Z']:
            self.assertEqual(self.occ.get(ch, 0), 0, ch)  # absent initials pinned zero

    def test_distinct_initials_and_examples(self):
        self.assertEqual(dict(sorted(self.dist.items())), {'A': 1, 'D': 3, 'F': 2, 'I': 1, 'K': 3, 'Q': 2, 'T': 3, '_': 3, 'a': 9, 'b': 2, 'c': 5, 'd': 3, 'e': 4, 'f': 4, 'g': 6, 'i': 7, 'j': 2, 'k': 3, 'l': 6, 'm': 7, 'n': 1, 'o': 4, 'p': 11, 'q': 5, 'r': 5, 's': 17, 't': 7, 'u': 4, 'w': 3, 'x': 1})
        self.assertEqual(sum(self.dist.values()), 134)
        examples = {k: sorted({i for i in self.ids if i[0] == k})[:3]
                     for k, _ in self.occ.most_common(5)}
        self.assertEqual(examples, {'p': ['p', 'parse_args', 'parse_gazebo_log'], 'r': ['r', 'range', 'rod_mass'], 's': ['saturation_fraction', 'savefig', 'sel'], 't': ['t', 'tanh', 'tau'], 'a': ['abs', 'add_argument', 'ap']})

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
        self.assertEqual(doc.count("kp=8, kd=0.55, ki=1.2"), 1)
        self.assertEqual(doc.count("hard cap 1.40"), 1)
        self.assertEqual(doc.count("integral clamp ±0.03"), 2)  # clamp 0.03
        self.assertIn("PD seed 42 | interrupted by VM restart, not claimed", doc)  # bench analytic

if __name__ == "__main__":
    unittest.main()
