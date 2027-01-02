"""make_assets.py identifier tar profile vs RUNBOOK.md (#7460). Static."""
import ast, io, tarfile, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/make_assets.py"
DOC = GD / "RUNBOOK.md"
def tar(i):
    n = len(i)
    if n <= 1: return 0.0
    buf = io.BytesIO(); data = i.encode()
    with tarfile.open(fileobj=buf, mode="w") as t:
        info = tarfile.TarInfo("id.txt"); info.size = len(data); info.mtime = 0
        t.addfile(info, io.BytesIO(data))
    return round(len(buf.getvalue()) * 8 / n, 3)
class IdTar(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(tar(i) for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({16384.0: 15, 20480.0: 48, 27306.667: 25, 11702.857: 9, 0.0: 8, 10240.0: 6, 13653.333: 4, 40960.0: 19, 8192.0: 4}))
    def test_doc_anchor(self):
        self.assertNotIn("make_assets.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 138)
if __name__ == "__main__":
    unittest.main()
