"""Static identifier-segment parity: pid_compare.py vs PID.md anchors (no import/execution)."""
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

def _segments(i):
    return i.split("_")  # empty parts count as empty segments

class TestIdentifierSegment(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))

    def test_total_distinct_and_roots(self):
        self.assertEqual(len(self.ids), 450)
        self.assertEqual(len(self.distinct), 134)
        self.assertEqual(sum(len(_segments(i)) for i in self.ids), 541)  # total_segments_occ
        self.assertEqual(sum(1 for i in self.ids for s in _segments(i) if s == ""), 38)  # empty_segments_occ
        self.assertEqual(sum(1 for i in self.ids for s in _segments(i) if s), 503)  # nonempty_segments_occ
        self.assertEqual(sum(len(_segments(i)) for i in self.distinct), 174)  # total_segments_distinct
        self.assertEqual(sum(1 for i in self.distinct for s in _segments(i) if s == ""), 10)  # empty_segments_distinct
        self.assertEqual(max(len(_segments(i)) for i in self.ids), 5)  # max_segments

    def test_segments_per_identifier_exact(self):
        self.assertEqual(dict(sorted(collections.Counter(len(_segments(i)) for i in self.ids).items())), {1: 374, 2: 65, 3: 9, 5: 2})
        self.assertEqual(dict(sorted(collections.Counter(len(_segments(i)) for i in self.distinct).items())), {1: 105, 2: 22, 3: 5, 5: 2})
        for k in [4]:  # absent segment counts pinned zero
            self.assertEqual(sum(1 for i in self.ids if len(_segments(i)) == k), 0, k)
        self.assertEqual(sorted(i for i in self.distinct if len(_segments(i)) == 5), ['__file__', '__name__'])  # max-segment examples

    def test_segment_lengths_and_examples(self):
        self.assertEqual(dict(sorted(collections.Counter(len(s) for i in self.ids for s in _segments(i)).items())), {0: 38, 1: 103, 2: 58, 3: 113, 4: 107, 5: 52, 6: 21, 7: 23, 8: 19, 9: 1, 10: 3, 14: 1, 16: 1, 17: 1})
        self.assertEqual(dict(sorted(collections.Counter(len(s) for i in self.distinct for s in _segments(i)).items())), {0: 10, 1: 16, 2: 15, 3: 37, 4: 33, 5: 22, 6: 12, 7: 10, 8: 12, 9: 1, 10: 3, 14: 1, 16: 1, 17: 1})
        for k in [11, 12, 13, 15]:  # absent segment lengths pinned zero
            self.assertEqual(sum(1 for i in self.ids for s in _segments(i) if len(s) == k), 0, k)
        self.assertEqual(sorted({s for i in self.distinct for s in _segments(i) if len(s) == 17}), ['FeedforwardParams'])  # longest segments
        self.assertEqual(sorted(i for i in self.distinct if "" in _segments(i)), ['_', '__file__', '__name__'])  # empty-segment examples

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
        self.assertEqual(doc.count("kp=8, kd=0.55, ki=1.2"), 1)
        self.assertEqual(doc.count("hard cap 1.40"), 1)  # cap 1.40
        self.assertEqual(doc.count("integral clamp \u00b10.03"), 2)  # clamp 0.03
        self.assertIn("PD seed 42 | interrupted by VM restart, not claimed", doc)  # bench analytic

if __name__ == "__main__":
    unittest.main()
