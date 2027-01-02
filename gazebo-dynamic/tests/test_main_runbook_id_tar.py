"""main.py identifier tar profile vs RUNBOOK.md (#7459). Static."""
import ast, io, tarfile, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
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
        self.assertEqual(self.counts, Counter({13653.333: 118, 6301.538: 11, 11702.857: 57, 9102.222: 42, 20480.0: 138, 5851.429: 11, 16384.0: 127, 6826.667: 17, 40960.0: 91, 10240.0: 30, 7447.273: 12, 27306.667: 107, 5461.333: 4, 0.0: 120, 8192.0: 10, 4096.0: 7, 4551.111: 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
