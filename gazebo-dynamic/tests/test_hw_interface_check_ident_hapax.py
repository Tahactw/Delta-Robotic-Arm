"""Identifier-hapax parity for hw_interface_check.py (Issue #4429, static, no sim).

Target is read as text and parsed with ast only; never imported/executed.
Identifiers collected from Name.id, arg.arg, FunctionDef/AsyncFunctionDef/
ClassDef.name, Attribute.attr, keyword.arg (skip None), distinct
case-sensitively. Hapax = distinct identifier with frequency exactly 1;
dis = frequency exactly 2; repeated = frequency at least 2.
Code-only divergence pinned: no identifier-hapax anchors in repo Markdown.
"""
import ast
import collections
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
TARGET = ROOT / "gazebo-dynamic" / "scripts" / "hw_interface_check.py"


def _identifiers():
    tree = ast.parse(TARGET.read_text(encoding="utf-8"))
    out = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Name):
            out.append(node.id)
        elif isinstance(node, ast.arg):
            out.append(node.arg)
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            out.append(node.name)
        elif isinstance(node, ast.Attribute):
            out.append(node.attr)
        elif isinstance(node, ast.keyword) and node.arg is not None:
            out.append(node.arg)
    return out


class TestHwInterfaceCheckIdentHapax(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ids = _identifiers()
        cls.freq = collections.Counter(cls.ids)
        cls.distinct = sorted(cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.ids), 200)
        self.assertEqual(len(self.distinct), 59)
        hapax = [s for s in self.distinct if self.freq[s] == 1]
        self.assertEqual(len(hapax), 16)
        self.assertEqual(sum(self.freq[s] for s in hapax), 16)
        self.assertEqual(len(self.ids) - len(hapax), 184)

    def test_hapax_and_dis_lists(self):
        self.assertEqual(
            sorted(s for s in self.distinct if self.freq[s] == 1),
            ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'],
        )
        self.assertEqual(
            sorted(s for s in self.distinct if self.freq[s] == 2),
            ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'],
        )
        self.assertEqual(
            sum(1 for s in self.distinct if self.freq[s] == 2),
            14,
        )

    def test_repeated_and_maximum(self):
        repeated = [s for s in self.distinct if self.freq[s] >= 2]
        self.assertEqual(len(repeated), 43)
        self.assertEqual(
            sum(self.freq[s] for s in repeated), 184
        )
        maxf = max(self.freq.values())
        self.assertEqual(maxf, 16)
        self.assertEqual(
            sorted(s for s in self.distinct if self.freq[s] == maxf),
            ['get'],
        )

    def test_frequency_of_frequencies(self):
        self.assertEqual(
            dict(sorted(collections.Counter(self.freq.values()).items())),
            {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1},
        )

    def test_no_documented_identifier_hapax_anchors(self):
        hits = []
        for md in ROOT.rglob("*.md"):
            if "identifier-hapax" in md.read_text(
                encoding="utf-8", errors="ignore"
            ):
                hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()
