"""metrics_report.py identifier-suffix distribution vs FILE_MAP.md (#4224). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/metrics_report.py"
DOC = GD / "FILE_MAP.md"
class IdSuffixes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(i.split("_")[-1] or "_" for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'SeriesStats': 7, 'TorqueStats': 3, 'FileReport': 6, 'seed': 7, 'float': 25, 'summarize': 3, 'inputs': 6, 'file': 6, 'duplicates': 2, 'aggregate': 3, 'fmt': 14, 'text': 5, 'parser': 7, 'main': 2, 'LIMIT': 3, 'RE': 7, 'COLUMNS': 2, 'dataclass': 3, 'add': 6, 'column': 33, 'str': 23, 'ArgumentParser': 2, 'int': 13, 'compile': 3, 'IGNORECASE': 3, 'count': 14, 'mean': 6, 'abs': 15, 'rms': 2, 'max': 13, 'samples': 4, 'percent': 5, 'path': 26, 'rows': 25, 's': 3, 'limit': 9, 'columns': 17, 'joint': 9, 'unit': 9, 'closure': 10, 'tracking': 4, 'cells': 5, 'of': 5, 'warnings': 11, 'match': 13, 'Optional': 18, 'raw': 11, 'values': 32, 'found': 5, 'dir': 4, 'parent': 2, 'candidates': 2, 'directory': 3, 'list': 16, 'Path': 13, 'report': 66, 'choice': 3, 'reports': 14, 'seen': 4, 'unique': 8, 'saturated': 6, 'dict': 5, 'value': 15, 'digits': 2, 'lines': 20, 'summary': 10, 'argparse': 2, 'argv': 3, 'args': 7, 'paths': 3, 'json': 2, '_': 2, 're': 6, 'field': 5, 'search': 1, 'name': 6, 'object': 2, 'strip': 5, 'ValueError': 3, 'len': 6, 'item': 6, 'OSError': 3, 'set': 1, 'fieldnames': 4, 'row': 6, 'next': 2, 'times': 4, 'sorted': 5, 'threshold': 3, 'peaks': 4, 'digest': 4, 'r': 18, 'sum': 9, 'warning': 2, 'append': 33, 'join': 1, 'argument': 3, 'payload': 2, 'all': 1, 'SystemExit': 1, 'isfinite': 1, 'Sequence': 4, 'resolved': 4, 'resolve': 2, 'matches': 7, 'handle': 2, 'reader': 3, 'c': 13, 'peak': 4, 'scale': 2, 'hexdigest': 1, 'print': 5, 'group': 2, 'math': 2, 'sqrt': 1, 'expanduser': 1, 'cwd': 2, 'open': 1, 'DictReader': 1, 'get': 2, 'v': 18, 'lower': 2, 'stats': 5, 'items': 2, 'Iterable': 1, 'stderr': 3, 'dumps': 1, 'absolute': 1, 'glob': 3, 'csv': 1, 'min': 1, 'any': 1, 'sha256': 1, 'sys': 3, 'asdict': 1, 'key': 4, 'exc': 1, 'hashlib': 1, 'bytes': 1, 'p': 2, 'module': 1}))
    def test_doc_anchor(self):
        self.assertIn("metrics_report.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 937)
if __name__ == "__main__":
    unittest.main()
