"""Static identifier-initial parity: seed_gate.py vs RUNBOOK.md anchors (no import/execution)."""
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

class TestIdentifierInitial(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.occ = collections.Counter(i[0] for i in cls.ids)
        cls.dist = collections.Counter(i[0] for i in set(cls.ids))

    def test_total_distinct_and_roots(self):
        self.assertEqual(len(self.ids), 875)
        self.assertEqual(len(set(self.ids)), 170)
        self.assertEqual(len(self.occ), 35)  # distinct_initials
        roots = (sum(c for k, c in self.occ.items() if k.isupper()),
                 sum(c for k, c in self.occ.items() if k.islower()),
                 self.occ["_"])
        self.assertEqual(roots, (89, 764, 22))  # upper/lower/underscore initial
        self.assertEqual(sum(roots), 875)

    def test_occurrence_initials_exact(self):
        self.assertEqual(dict(sorted(self.occ.items())), {'A': 2, 'D': 39, 'E': 2, 'I': 2, 'J': 1, 'O': 8, 'P': 11, 'S': 9, 'T': 11, 'U': 2, 'V': 2, '_': 22, 'a': 46, 'b': 7, 'c': 75, 'd': 31, 'e': 13, 'f': 52, 'g': 4, 'h': 4, 'i': 38, 'j': 12, 'k': 3, 'l': 32, 'm': 48, 'n': 9, 'o': 20, 'p': 68, 'r': 88, 's': 129, 't': 46, 'u': 3, 'v': 29, 'w': 6, 'z': 1})
        self.assertEqual([[k, v] for k, v in self.occ.most_common(5)], [['s', 129], ['r', 88], ['c', 75], ['p', 68], ['f', 52]])
        for ch in ['q', 'x', 'y', 'B', 'C', 'F', 'G', 'H', 'K', 'L', 'M', 'N', 'Q', 'R', 'W', 'X', 'Y', 'Z']:
            self.assertEqual(self.occ.get(ch, 0), 0, ch)  # absent initials pinned zero

    def test_distinct_initials_and_examples(self):
        self.assertEqual(dict(sorted(self.dist.items())), {'A': 1, 'D': 8, 'E': 2, 'I': 2, 'J': 1, 'O': 2, 'P': 1, 'S': 3, 'T': 4, 'U': 1, 'V': 1, '_': 7, 'a': 9, 'b': 2, 'c': 15, 'd': 6, 'e': 4, 'f': 8, 'g': 1, 'h': 2, 'i': 7, 'j': 2, 'k': 1, 'l': 8, 'm': 10, 'n': 1, 'o': 5, 'p': 10, 'r': 15, 's': 16, 't': 8, 'u': 1, 'v': 2, 'w': 3, 'z': 1})
        self.assertEqual(sum(self.dist.values()), 170)
        examples = {k: sorted({i for i in self.ids if i[0] == k})[:3]
                     for k, _ in self.occ.most_common(5)}
        self.assertEqual(examples, {'s': ['s', 'saturated_rows', 'saturation_pct'], 'r': ['r', 'raw', 're'], 'c': ['c', 'cap', 'check'], 'p': ['parent', 'parse_args', 'parse_seeds'], 'f': ['failed', 'failure', 'failures']})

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
        self.assertEqual(doc.count("1.40"), 2)  # torque cap 1.40
        self.assertEqual(doc.count("6/6 verified"), 2)
        self.assertNotIn("seed_gate", doc)  # script unnamed in RUNBOOK

if __name__ == "__main__":
    unittest.main()
