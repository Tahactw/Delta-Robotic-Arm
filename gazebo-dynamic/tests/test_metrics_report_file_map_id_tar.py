"""metrics_report.py identifier tar profile vs FILE_MAP.md (#7461). Static."""
import ast, io, tarfile, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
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
        self.assertEqual(self.counts, Counter({7447.273: 34, 8192.0: 34, 9102.222: 25, 5461.333: 12, 6826.667: 27, 27306.667: 123, 20480.0: 130, 4096.0: 3, 11702.857: 69, 5851.429: 22, 16384.0: 131, 10240.0: 52, 13653.333: 191, 4818.824: 2, 4551.111: 2, 3900.952: 5, 3276.8: 3, 6301.538: 9, 5120.0: 6, 40960.0: 6, 0.0: 51}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
