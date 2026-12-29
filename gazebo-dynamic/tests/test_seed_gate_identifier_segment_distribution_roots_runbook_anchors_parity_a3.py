"""Static identifier-segment parity: seed_gate.py vs RUNBOOK.md anchors (no import/execution)."""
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

def _segments(i):
    return i.split("_")  # empty parts count as empty segments

class TestIdentifierSegment(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))

    def test_total_distinct_and_roots(self):
        self.assertEqual(len(self.ids), 875)
        self.assertEqual(len(self.distinct), 170)
        self.assertEqual(sum(len(_segments(i)) for i in self.ids), 1133)  # total_segments_occ
        self.assertEqual(sum(1 for i in self.ids for s in _segments(i) if s == ""), 39)  # empty_segments_occ
        self.assertEqual(sum(1 for i in self.ids for s in _segments(i) if s), 1094)  # nonempty_segments_occ
        self.assertEqual(sum(len(_segments(i)) for i in self.distinct), 254)  # total_segments_distinct
        self.assertEqual(sum(1 for i in self.distinct for s in _segments(i) if s == ""), 17)  # empty_segments_distinct
        self.assertEqual(max(len(_segments(i)) for i in self.ids), 5)  # max_segments

    def test_segments_per_identifier_exact(self):
        self.assertEqual(dict(sorted(collections.Counter(len(_segments(i)) for i in self.ids).items())), {1: 714, 2: 104, 3: 29, 4: 16, 5: 12})
        self.assertEqual(dict(sorted(collections.Counter(len(_segments(i)) for i in self.distinct).items())), {1: 122, 2: 28, 3: 10, 4: 4, 5: 6})
        for k in []:  # absent segment counts pinned zero
            self.assertEqual(sum(1 for i in self.ids if len(_segments(i)) == k), 0, k)
        self.assertEqual(sorted(i for i in self.distinct if len(_segments(i)) == 5), ['DEFAULT_MAX_CLOSURE_MAX_MM', 'DEFAULT_MAX_CLOSURE_MEAN_MM', 'DEFAULT_MIN_PICK_SUCCESS_PCT', '__doc__', '__file__', '__name__'])  # max-segment examples

    def test_segment_lengths_and_examples(self):
        self.assertEqual(dict(sorted(collections.Counter(len(s) for i in self.ids for s in _segments(i)).items())), {0: 39, 1: 36, 2: 27, 3: 223, 4: 233, 5: 150, 6: 126, 7: 123, 8: 54, 9: 52, 10: 63, 14: 2, 15: 1, 18: 4})
        self.assertEqual(dict(sorted(collections.Counter(len(s) for i in self.distinct for s in _segments(i)).items())), {0: 17, 1: 5, 2: 11, 3: 49, 4: 49, 5: 28, 6: 26, 7: 31, 8: 13, 9: 8, 10: 13, 14: 1, 15: 1, 18: 2})
        for k in [11, 12, 13, 16, 17]:  # absent segment lengths pinned zero
            self.assertEqual(sum(1 for i in self.ids for s in _segments(i) if len(s) == k), 0, k)
        self.assertEqual(sorted({s for i in self.distinct for s in _segments(i) if len(s) == 18}), ['TemporaryDirectory', 'UnicodeDecodeError'])  # longest segments
        self.assertEqual(sorted(i for i in self.distinct if "" in _segments(i)), ['_', '__doc__', '__file__', '__name__', '_parse_finite', '_require_int', '_write_fixture'])  # empty-segment examples

    def test_no_identifier_segment_anchors_in_markdown(self):
        hits = [str(p.relative_to(ROOT)) for p in ROOT.rglob("*.md")
                if ".git" not in p.parts
                and "identifier-segment" in p.read_text(encoding="utf-8", errors="ignore")]
        self.assertEqual(hits, [])  # code-only divergence pinned
        doc = DOC.read_text(encoding="utf-8")
        for pat in (r"identifier-segment", r"identifier_segment", r"segment"):
            self.assertEqual(len(re.findall(pat, doc, re.I)), 0, pat)

    def test_doc_anchors_kept(self):
        doc = DOC.read_text(encoding="utf-8")
        self.assertEqual(doc.count("6/6 verified"), 2)  # cap 1.40/6/6 kept
        self.assertEqual(doc.count("1.40"), 2)
        self.assertEqual(doc.count("seed_gate"), 0)  # seed_gate unnamed

if __name__ == "__main__":
    unittest.main()
