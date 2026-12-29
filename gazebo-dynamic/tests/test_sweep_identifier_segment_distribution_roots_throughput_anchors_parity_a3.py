"""Static identifier-segment parity: sweep.py vs THROUGHPUT.md anchors (no import/execution)."""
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

def _segments(i):
    return i.split("_")  # empty parts count as empty segments

class TestIdentifierSegment(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.distinct = sorted(set(cls.ids))

    def test_total_distinct_and_roots(self):
        self.assertEqual(len(self.ids), 415)
        self.assertEqual(len(self.distinct), 102)
        self.assertEqual(sum(len(_segments(i)) for i in self.ids), 491)  # total_segments_occ
        self.assertEqual(sum(1 for i in self.ids for s in _segments(i) if s == ""), 20)  # empty_segments_occ
        self.assertEqual(sum(1 for i in self.ids for s in _segments(i) if s), 471)  # nonempty_segments_occ
        self.assertEqual(sum(len(_segments(i)) for i in self.distinct), 130)  # total_segments_distinct
        self.assertEqual(sum(1 for i in self.distinct for s in _segments(i) if s == ""), 12)  # empty_segments_distinct
        self.assertEqual(max(len(_segments(i)) for i in self.ids), 5)  # max_segments

    def test_segments_per_identifier_exact(self):
        self.assertEqual(dict(sorted(collections.Counter(len(_segments(i)) for i in self.ids).items())), {1: 358, 2: 50, 4: 2, 5: 5})
        self.assertEqual(dict(sorted(collections.Counter(len(_segments(i)) for i in self.distinct).items())), {1: 85, 2: 13, 4: 1, 5: 3})
        for k in [3]:  # absent segment counts pinned zero
            self.assertEqual(sum(1 for i in self.ids if len(_segments(i)) == k), 0, k)
        self.assertEqual(sorted(i for i in self.distinct if len(_segments(i)) == 5), ['__doc__', '__file__', '__name__'])  # max-segment examples

    def test_segment_lengths_and_examples(self):
        self.assertEqual(dict(sorted(collections.Counter(len(s) for i in self.ids for s in _segments(i)).items())), {0: 20, 1: 39, 2: 47, 3: 102, 4: 124, 5: 50, 6: 41, 7: 25, 8: 28, 9: 6, 10: 7, 11: 1, 14: 1})
        self.assertEqual(dict(sorted(collections.Counter(len(s) for i in self.distinct for s in _segments(i)).items())), {0: 12, 1: 7, 2: 6, 3: 21, 4: 26, 5: 19, 6: 12, 7: 9, 8: 8, 9: 4, 10: 4, 11: 1, 14: 1})
        for k in [12, 13]:  # absent segment lengths pinned zero
            self.assertEqual(sum(1 for i in self.ids for s in _segments(i) if len(s) == k), 0, k)
        self.assertEqual(sorted({s for i in self.distinct for s in _segments(i) if len(s) == 14}), ['ArgumentParser'])  # longest segments
        self.assertEqual(sorted(i for i in self.distinct if "" in _segments(i)), ['__doc__', '__file__', '__name__'])  # empty-segment examples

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
        self.assertEqual(doc.count("12/12"), 2)  # measured 12/12, Dash gate record
        self.assertEqual(doc.count("cycle 10.36 s/cube"), 2)
        self.assertEqual(doc.count("0.79%"), 2)  # saturation 0.79%
        self.assertEqual(doc.count("13.0"), 1)  # withdrawn, not re-measured

if __name__ == "__main__":
    unittest.main()
